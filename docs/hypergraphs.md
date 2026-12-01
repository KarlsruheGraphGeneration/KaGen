# Hypergraph option strings and validation

Use the same option string with the CLI or C++ library:

```sh
mpirun -np 4 build/app/KaGen -o example.hgr options \
  'hgnm;n=10000;m=20000;k=4;lower-size-bound=2;upper-size-bound=8;seed=17;validate'
```

```cpp
kagen::KaGen generator(MPI_COMM_WORLD);
auto hypergraph = generator.GenerateHypergraphFromOptionString(
    "hgnm;n=10000;m=20000;k=4;lower-size-bound=2;upper-size-bound=8;seed=17;validate");
```

The result is a `kagen::Hypergraph` with dedicated incidence arrays and optional
compressed pin ranges.
Both the option-string CLI and named hypergraph subcommands default to hMetis output.
An explicit incompatible format, such as `-f edgelist` or `-f parhip`, is an error;
it is never silently replaced or skipped.
Hypergraph I/O supports native hMetis input and output, including vertex and hyperedge weights.
There is no public binary hypergraph format.

## Reader/writer compatibility

KaGen checks every selected output format before generation, temporary buffering,
or opening/truncating output files. Native hypergraphs may be written using `hmetis` or `zoltan`;
`coordinates` is allowed for coordinate output, and `noop` discards output.
Graph-only formats (including `hmetis-directed` and the experimental graph-conversion
writers) are rejected for hypergraph generators or hypergraph readers. A single
unsupported entry rejects the entire output-format list, including in external-memory mode.

The factory APIs also check compatibility. Factories advertise `CanRead(GraphType)`
and `CanWrite(GraphType)`, and the public `CreateReader`, `CreateHypergraphReader`,
`CreateWriter` and `CreateHypergraphWriter` calls check those capabilities.
Graphs and hypergraphs have separate reader interfaces: a `GraphReader` returns
a `Graph`, a `HypergraphReader` returns a `Hypergraph`. Writer dispatch uses the
result type, including on ranks that own no hyperedges.

`CreateGraphReader` and `CreateHypergraphReader` select the format by name or
file extension and fail before opening the file if that format cannot read the
requested kind. `ResolveInputType` decides from the format alone whether an input
is a graph or a hypergraph; `hmetis` is read as a hypergraph.

Programmatic callers that pass a configuration to `CreateConfigFromString` can set
`output_graph.formats_explicit=true` to preserve an explicitly selected `edgelist`
format for rejection by the disk-output path. The CLI sets this automatically for `-f`.

## hMetis input and output

The original graph writer maps every ordinary graph edge to a two-pin hyperedge.
The hypergraph branch already had a native hypergraph writer, including expansion
of compressed pin ranges, but no native reader. The reader added here adapts
DistHGP's independent vertex/hyperedge distribution approach using KaGen's mmap
tokenizer and range helpers. The native writer now handles both weight arrays,
including the distributed vertex-weight footer.

```sh
mpirun -np 4 build/app/KaGen -f hmetis -o output.hgr file \
  --filename input.hgr --input-format hmetis \
  --hyperedge-distribution balance-pins --hypervertex-distribution balance-degrees
```

The corresponding library option string is:

```text
file;filename=input.hgr;input_format=hmetis;hyperedge_distribution=balance-pins;hypervertex_distribution=balance-degrees
```

Input format inference recognizes `.hgr` and `.hmetis`. The reader accepts hMetis
formats `0` (unweighted), `1` (hyperedge weights), `10` (vertex weights), and `11`
(both), with one scalar weight per vertex. Signed weights, comments, whitespace,
CRLF and a missing final newline are supported. IDs must be one-based and within
the header's vertex domain; malformed/truncated records, extra data, integer
overflow and additional weight constraints are rejected. Empty and singleton
hyperedges, isolated vertices, pin order and repeated pins are preserved; the
optional structural validator rejects repeated pins.

By default vertices and hyperedges are independently balanced by count.
`hyperedge_distribution` selects `balance-edges` or `balance-pins`;
`hypervertex_distribution` selects `balance-vertices` or `balance-degrees`.
Pin/degree balancing places boundaries between whole hyperedges/vertices; a
large individual item can therefore cause imbalance. Zero-total workloads fall
back to count balancing. Root-only and explicit vertex distributions are also
supported.

In-memory generation reads collectively and builds no global index. Each rank
scans one line-aligned byte range of the file; the ranks combine their record,
pin and vertex-weight counts with prefix sums and agree on the byte offsets
where each rank's hyperedges begin. Every rank then parses only the hyperedges it
owns and the vertex weights of its vertex range. For degree balancing,
each rank counts degrees for a temporary block of `n / p` vertices, sends the
counts of other blocks' vertices to their owners in one all-to-all exchange, and
places the boundaries that fall into its block after a prefix sum. This needs
`O(n / p)` memory per rank, which suits strong scaling, where `n / p` shrinks as
`p` grows. Malformed input detected by any rank is reported on all ranks.

Streaming and external-memory generation use virtual chunks rather than MPI
ranks, so they cannot read collectively: each chunk scans the file on its own.
This is correct but rescans the file once or twice per chunk. Degree balancing
needs the exchange of vertex degrees between ranks, so chunked reads balance
vertex counts instead and print a warning; pin balancing of hyperedges works in
both modes. This is text parsing, not a binary random-access reader.

The native writer emits one row per hyperedge, expanding compact pin ranges
and writing each vertex at most once in increasing ID order. Separate hyperedges
with identical pin sets retain their multiplicity and weights. Shared-file output
writes all hyperedge rows before all vertex weights in global vertex order.
Per-rank output uses local counts in the header, global one-based pin IDs, and
the rank's own vertex weights after the hyperedge rows. These files are rank
fragments and can reference vertices owned by other ranks.
Native weighted input/output also works through external-memory buffering; those
temporary buffers are private implementation files, not a public binary format.
Generated weights and permutations remain outside this change.

Ordinary undirected graphs can also be written as hMetis. An edge stored in both
directions is emitted once, and loops are written as singleton hyperedges.
`hmetis-directed` writes one record per arc for ordinary graphs. hMetis readers
interpret those records as hyperedges, so arc direction is lost.

## Zoltan text output

Select `-f zoltan` to write the `.hg` format consumed by Zoltan's `zdrive` with
`File Type = hypergraph`. Its layout is defined by the official
[`HG_readfile` implementation](https://github.com/sandialabs/Zoltan/blob/main/src/driver/dr_hg_readfile.c).
The [driver documentation](https://sandialabs.github.io/Zoltan/dev_html/dev_driver.html)
describes running `zdrive`.

```sh
mpirun -np 4 build/app/KaGen -f zoltan -o output.hg file \
  --filename input.hgr --input-format hmetis
```

For at least two vertices, the header is `n m pins NM`: `N` and `M` are separate
single-digit vertex/hyperedge weight dimensions (`00`, `01`, `10`, or `11`).
Each of the next `m` lines contains an optional hyperedge weight followed by the
one-based vertex IDs of its pins. Optional vertex weights follow, one per line.
For zero or one vertex, the writer uses the reader's explicit one-based PaToH
header (`1 n m pins code`), avoiding its automatic format-detection ambiguity.
Isolated vertices, empty hyperedges, supplied scalar weights and expanded
compressed ranges are preserved. Pin counts include range expansion.

This file layout lists vertices per hyperedge. Zoltan also accepts
[`ZOLTAN_COMPRESSED_VERTEX`](https://sandialabs.github.io/Zoltan/ug_html/ug_query_lb.html)
through its callback API; that is a separate vertex-to-incident-hyperedge memory
representation, not this `.hg` file layout. No transpose or reverse incidence
structure is needed for `.hg` output.

The writer produces one shared `.hg` file in both in-memory and external-memory
mode. Selecting `--distributed-output` with Zoltan output is an error. Zoltan's
parallel input mode reads separate portions of that same shared file.
The reference `.hg` reader stores counts/vertex IDs in `int`, so output exceeding
`INT_MAX` vertices or pins, or `INT_MAX - 1` hyperedges, is rejected. It reads weights as `float`,
so consumers may round large integer weights even though the file preserves the
integer text. This addition provides a hypergraph-only writer, not a Zoltan reader.

## Names and syntax

Select `hgnm`, `hgnp`, `hrgg2d`, `hrhg`, or `cigam`, either as a flag or through
`type=<name>`. The original names `h_gnm`, `h_gnp`, `hyper_rgg2d`, and
`hyper_hyperbolic` remain supported; `hyper_gnm`, `hyper_gnp` and `hyper_rhg` are aliases.

Separate options with semicolons and list elements with commas. Hyphens and
underscores in keys are interchangeable. Boolean values accept `1/0`, `true/false`
or `yes/no`; a bare flag means true. Conflicting aliases and malformed new numeric
or list values are rejected. Unknown options retain the existing unused-option warning.

Common options include `n`, `N`, `m`, `M`, `k`, `seed`, `quiet`, `debug` and `validate`.
`N`/`M` are base-2 exponents. `fast`/`allow_duplicates` permits duplicate hyperedges
where supported. `approx` or `exact` selects the Erdos–Renyi sampling mode.
General weight generation and vertex/hyperedge permutation support are not added by this change.

## Model controls

| Model | Options |
| --- | --- |
| HGNM | `lower-size-bound`, `upper-size-bound`, `alpha` (alias `decay`), `deterministic-size-distribution`, `size-decay`, `pin-budget` |
| HGNP | Size bounds or `sizes`; `p`/`prob`, `size-probs`, `size-probs-file`, `size-expected`, `size-expected-file`, `edge-budget`, `size-decay`, `pin-budget` |
| HRGG2D | `r`/`radius`/`fixed-radius`, or `radius-exponent`; `minr`, `maxr`, expected size bounds, `pin-budget`, `rq`/`radius-quantile`, `coordinates` |
| HRHG | Geometric options above plus `gamma`, `center-g`, `hp-floats`/`no-hp-floats` |
| CIGAM | `lambda`, `c`, `breakpoints`, `sizes` or size bounds, `mode`, `edge-budget`, `size-decay` |

Config-field spellings such as `size_dist_lower_bound`, `size_dist_pin_budget`,
`size_probabilities`, `size_expected_counts`, `min_hyperedge_radius`,
`max_hyperedge_radius`, `hyperedge_radius_exponent`, `center_plexp` and `cigam_*`
are also accepted. `EB`/`log-edge-budget` and `PB`/`log-pin-budget` specify base-2
budget exponents. Do not combine an exact budget with its logarithmic form.

For geometric models, `radius-exponent` or `pin-budget` selects random radii.
Use either a fixed radius or a radius distribution. Radius bounds and corresponding
expected size bounds are alternatives. Geometric size bounds and pin budgets
describe expectations, not strict bounds on every realized hyperedge.
Boundary processing uses `exact`, `approx-range` or `approx-floyd`, alternatively
`partial-cell-mode=exact|range|floyd`.

HGNP probability/count vectors refer to consecutive sizes starting at the lower
size bound. With `sizes=2,4`, vectors instead refer to the distinct explicit sizes
in increasing order and must have exactly one entry per size. Explicit sizes
cannot be combined with size bounds or budget-based HGNP modes. Numeric files
have one probability/expected count per line, as with the existing CLI.

CIGAM modes are `paper` (aliases `reference`, `python`), `exact`, and `approx`
(alias `fast` when used as a mode value). This is separate from the bare `fast`
flag controlling duplicate checks. Budget scaling and size-decay weighting have
the same mode restrictions as the existing CIGAM CLI.

Examples:

```text
hgnp;n=100;k=4;sizes=2,4;size-probs=0.01,0.00001;validate
hrgg2d;n=1000;m=200;k=4;radius-exponent=2.5;minr=0.03;maxr=0.1;approx-floyd;validate
hrhg;n=1000;m=200;gamma=2.6;center-g=2.8;r=1;validate
cigam;n=128;k=4;sizes=3;lambda=1;c=2;breakpoints=1;mode=exact;edge-budget=64;validate
```

## Reproducibility

The seed must match across MPI ranks. Reproduce a run with the same generator
parameters, seed, MPI process count and build environment. For both graph and
hypergraph generators, the seed alone does not promise the same global instance
when the process count changes. A fixed virtual partition count can help in some
models, but is not a universal guarantee. No seed or sampling algorithm was changed.

## Validation

Enable with CLI `--validate`/`-V`, option-string `validate`, or the existing library
verification setting. `ValidateHypergraph(graph, allow_multi_edges, comm)` in
`kagen/tools/validator.h` can also validate an existing hypergraph collectively.

The validator checks:

- Consecutive, non-overlapping rank vertex ranges beginning at zero.
- Monotone offset arrays beginning at zero and ending at their payload size.
- Agreement between explicit-pin and range hyperedge counts.
- Global vertex ID bounds, valid nonempty pin ranges, and absence of repeated pins,
  including overlaps between ranges and explicit pins.
- Correct lengths of optional weight arrays, without generating or changing weights.
- Duplicate hyperedges across ranks when the selected model forbids them.

Duplicate detection canonicalizes edges as interval sequences and compares complete
records after hash-based redistribution. It is exact even if hashes collide and
does not expand compressed ranges. It requires additional memory/communication;
records exceeding the implementation's MPI `int` count limits are rejected explicitly.
Rank-local failures are agreed collectively before the next communication phase.

HGNM, HGNP and CIGAM reject duplicate hyperedges unless `fast`/`allow_duplicates`
is enabled. Geometric models permit identical pin sets from distinct centers, and
may also contain empty/singleton hyperedges. Duplicate pins are always invalid.
Structural validation does not prove sampling distributions or expected budgets.
Hypergraph validation currently requires in-memory generation; external-memory
generation rejects a validation request instead of silently skipping it.
