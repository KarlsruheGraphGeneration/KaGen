#pragma once

#include "kagen/kagen.h"

#include <mpi.h>

#include <vector>

namespace kagen {
SInt FindNumberOfGlobalNodes(VertexRange vertex_range, MPI_Comm comm);

SInt FindNumberOfGlobalEdges(const Edgelist& edges, MPI_Comm comm);

std::vector<SInt> GatherNumberOfEdges(const Edgelist& edges, MPI_Comm comm);

SInt    ReduceSum(SInt value, MPI_Comm comm);
SInt    ReduceMin(SInt value, MPI_Comm comm);
LPFloat ReduceMean(SInt value, MPI_Comm comm);
SInt    ReduceMax(SInt value, MPI_Comm comm);
LPFloat ReduceSD(SInt value, MPI_Comm comm);

struct DegreeStatistics {
    SInt    min;
    LPFloat mean;
    SInt    max;
};

DegreeStatistics ReduceDegreeStatistics(const Edgelist& edges, SInt global_num_nodes, MPI_Comm comm);
DegreeStatistics ReduceDegreeStatistics(const XadjArray& xadj, SInt global_num_nodes, MPI_Comm comm);

std::vector<SInt> ComputeDegreeBins(const Edgelist& edges, VertexRange vertex_range, MPI_Comm comm);
std::vector<SInt> ComputeDegreeBins(const XadjArray& xadj, MPI_Comm comm);

//! Bin 0 counts zeros, bin i > 0 counts values in [2^(i-1), 2^i). Results are valid on the root only.
std::vector<SInt> ComputeHyperedgeSizeBins(const Hypergraph& graph, MPI_Comm comm);
std::vector<SInt> ComputeHypergraphNodeDegreeBins(const Hypergraph& graph, MPI_Comm comm);

double ComputeEdgeLocality(const Edgelist& edges, VertexRange vertex_range, MPI_Comm comm);
double ComputeEdgeLocality(const AdjncyArray& adjncy, VertexRange vertex_range, MPI_Comm comm);

SInt ComputeNumberOfGhostNodes(const Edgelist& edges, VertexRange vertex_range, MPI_Comm comm);
SInt ComputeNumberOfGhostNodes(const AdjncyArray& adjncy, VertexRange vertex_range, MPI_Comm comm);

void PrintBasicStatistics(
    const XadjArray& xadj, const AdjncyArray& adjncy, VertexRange vertex_range, bool root, MPI_Comm comm);

void PrintBasicStatistics(const Edgelist& edges, VertexRange vertex_range, bool root, MPI_Comm comm);

void PrintAdvancedStatistics(
    const XadjArray& xadj, const AdjncyArray& adjncy, VertexRange vertex_range, bool root, MPI_Comm comm);

void PrintAdvancedStatistics(Edgelist& edges, VertexRange vertex_range, bool root, MPI_Comm comm);

void PrintBasicHypergraphStatistics(const Hypergraph& graph, bool root, MPI_Comm comm);

void PrintAdvancedHypergraphStatistics(const Hypergraph& graph, bool root, MPI_Comm comm);
} // namespace kagen
