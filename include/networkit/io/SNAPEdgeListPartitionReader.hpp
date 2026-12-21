/*
 * SNAPEdgeListPartitionReader.hpp
 *
 *  Created on: Jun 20, 2013
 *      Author: forigem
 */

#ifndef NETWORKIT_IO_SNAP_EDGE_LIST_PARTITION_READER_HPP_
#define NETWORKIT_IO_SNAP_EDGE_LIST_PARTITION_READER_HPP_

#include <unordered_map>

#include <networkit/graph/Graph.hpp>
#include <networkit/structures/Cover.hpp>

namespace NetworKit {

/**
 * @ingroup io
 * Reads the clustering files from the SNAP collection.
 */
class SNAPEdgeListPartitionReader final {
public:
    /**
     * Reads a SNAP community file: each line lists the whitespace-separated ids of one
     * community's nodes. Empty lines and lines starting with '#' are skipped. Communities get
     * the ids 0, 1, ... in the order of their lines.
     *
     * @param path Path to the community file.
     * @param mapNodeIds Maps the node ids of the file to the nodes of @a G. Ids that it does not
     * contain are skipped with a warning.
     * @param G The graph whose nodes the communities contain.
     * @throws std::runtime_error if the file cannot be read or a line contains a token that is
     * not a node id.
     * @throws std::invalid_argument if @a mapNodeIds maps an id of the file to a node that is
     * not in @a G.
     * @return The communities as a Cover.
     */
    Cover read(std::string_view path, std::unordered_map<node, node> &mapNodeIds, Graph &G);
};

} /* namespace NetworKit */
#endif // NETWORKIT_IO_SNAP_EDGE_LIST_PARTITION_READER_HPP_
