/*
 * SNAPEdgeListPartitionReader.cpp
 *
 *  Created on: Jun 20, 2013
 *      Author: forigem
 */

#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include <networkit/auxiliary/Log.hpp>
#include <networkit/io/SNAPEdgeListPartitionReader.hpp>

namespace NetworKit {

Cover SNAPEdgeListPartitionReader::read(std::string_view path,
                                        std::unordered_map<node, node> &mapNodeIds, Graph &G) {
    std::ifstream file(path.data());
    if (!file.good()) {
        throw std::runtime_error("unable to read from file");
    }

    Cover communities(G.upperNodeIdBound());
    std::string line;
    index community = 0;
    while (std::getline(file, line)) {
        if (line.empty() || line.starts_with('#')) {
            continue;
        }
        communities.setUpperBound(community + 1);
        std::istringstream linestream(line);
        node current;
        while (linestream >> current) {
            const auto it = mapNodeIds.find(current);
            if (it == mapNodeIds.end()) {
                WARN("unknown node ID found (", current, ") and ignored");
                continue;
            }
            if (!G.hasNode(it->second)) {
                throw std::invalid_argument("node id map points to node "
                                            + std::to_string(it->second)
                                            + ", which is not in the graph");
            }
            communities.addToSubset(community, it->second);
        }
        if (!linestream.eof()) {
            throw std::runtime_error("malformed line: " + line);
        }
        ++community;
    }
    return communities;
}

} /* namespace NetworKit */
