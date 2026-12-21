
#ifndef NETWORKIT_IO_DOT_PARTITION_WRITER_HPP_
#define NETWORKIT_IO_DOT_PARTITION_WRITER_HPP_

#include <map>

#include <networkit/graph/Graph.hpp>
#include <networkit/structures/Partition.hpp>

namespace NetworKit {

/**
 * @ingroup io
 * Writes a graph in the DOT format with each node colored by its subset of a partition.
 */
class DotPartitionWriter final {
public:
    /**
     * Writes @a graph to @a path with each node colored and labeled by its subset in @a zeta.
     * Isolated nodes are not written.
     */
    void write(Graph &graph, Partition &zeta, std::string_view path) const;

    /**
     * Maps the subsets of the non-isolated nodes to hues in [0, 1), spread evenly in the order
     * of the subset ids.
     */
    std::map<index, double> createHueMap(Graph &graph, Partition &zeta) const;
};

} /* namespace NetworKit */
#endif // NETWORKIT_IO_DOT_PARTITION_WRITER_HPP_
