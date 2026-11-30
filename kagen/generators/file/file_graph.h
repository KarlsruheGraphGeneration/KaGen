#pragma once

#include "kagen/generators/generator.h"
#include "kagen/io.h"

namespace kagen {
class FileGraphFactory : public GeneratorFactory {
public:
    PGeneratorConfig NormalizeParameters(PGeneratorConfig config, PEID rank, PEID size, bool output) const final;
    std::unique_ptr<Generator> Create(const PGeneratorConfig& config, PEID rank, PEID size) const final;
};

class FileGraphGenerator : public Generator {
public:
    FileGraphGenerator(const PGeneratorConfig& config, const PEID rank, const PEID size);

protected:
    void GenerateEdgeList() final;

    void GenerateCSR() final;

    void FinalizeEdgeList(MPI_Comm comm) final;

    void FinalizeCSR(MPI_Comm comm) final;

private:
    void GenerateImpl(GraphRepresentation representation);

    bool Output() const;

    const PGeneratorConfig& config_;

    PEID rank_;
    PEID size_;

    GraphFragment fragment_;
};
class FileHypergraphGenerator : public HypergraphGenerator {
public:
    FileHypergraphGenerator(const InputGraphConfig& config, PEID rank, PEID size);

protected:
    void GenerateCSR() final;

private:
    const InputGraphConfig& config_;
    PEID rank_;
    PEID size_;
};
} // namespace kagen
