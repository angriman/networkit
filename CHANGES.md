
# API Breaking Changes

API-breaking changes are extracted and filtered by using [ABI-compliance checker](https://lvc.github.io/abi-compliance-checker/) together with [ABI-dumper](https://github.com/lvc/abi-dumper) for C++ core-library and the Cython-interface. Native Python-code functions are covered by diffs.

## Unreleased

### Function/Class removed

- Algebraic
  - `CSRGeneralMatrix::operator!=`, `DynamicMatrix::operator!=` and `Vector::operator!=`

- Aux
  - The header `TemplateUtils.hpp` with `AUX_REQUIRE`, `AUX_DUMMY_ARGUMENT`, `Aux::decay_t`, `Aux::boolToType`, `Aux::isSame` and `Aux::isBaseOrSame`. Use the standard type traits or concepts instead.
  - `AlignedAllocator::operator!=`

- Dynamics
  - `GraphEvent::operator!=`

- Graph
  - `operator!=` of the node, neighbor, edge and attribute iterators and of the `DHBGraph` neighbor iterators

- Viz
  - `Point::operator!=`

Remark: C++20 rewrites `a != b` as `!(a == b)`, so comparisons with `!=` still compile. Only explicit calls of `operator!=` break.

### Function/Class now deprecated

- Aux
  - `Aux::StringTools::starts_with` and `Aux::StringTools::ends_with`. Use `std::string_view::starts_with` and `std::string_view::ends_with` instead.

- Centrality (Python)
  - `SinkHandling.L2_NORM`. Use `SinkHandling.DISTRIBUTE_SINKS` instead.

### Behavior changes

- Algebraic
  - `DenseMatrix`, `DynamicMatrix`, `Vector`, `GraphBLAS::MxV`, `SparseAccumulator::scatter`, `AlgebraicTriangleCounting::score` and the `CSRGeneralMatrix` constructor from row vectors throw `std::invalid_argument` for mismatched dimensions or orientations and for out-of-range indices. Before, they checked these only with assertions, so release builds read or wrote out of bounds.
  - Python: `algebraic.laplacianEigenvector(G, i)` and `algebraic.adjacencyEigenvector(G, i)` return the `i`-th eigenpair, and raise `ValueError` for a negative `i`. Before, with `reverse=False` they returned the largest eigenpair for every `i`.

- Centrality
  - `ApproxBetweenness` and `DynApproxBetweenness` throw `std::invalid_argument` unless `epsilon` and `universalConstant` are positive and `delta` lies in (0, 1). `EstimateBetweenness` throws for 0 samples, `ApproxCloseness` for 0 samples or a negative `epsilon`, and `ApproxElectricalCloseness` unless `epsilon` is positive and `kappa` lies in (0, 1). Before, `run()` looped forever or returned NaN scores.
  - `PageRank` throws `std::invalid_argument` if the damping factor is not in [0, 1) or the tolerance is not positive. Before, `run()` could loop forever.
  - `KPathCentrality` throws `std::invalid_argument` for an edge weight that is not positive.
  - `SpanningEdgeCentrality` throws `std::invalid_argument` for a directed graph or a graph whose node ids are not compact.
  - `TopCloseness` throws `std::runtime_error` if `k` is 0 or exceeds the number of nodes. If fewer than `k` nodes have outgoing edges, it fills the top-k list with the remaining nodes. Before, the missing entries were node 0 with score 0.
  - `CoreDecomposition::getPartition` leaves deleted nodes unassigned. Before, each deleted node was in a singleton subset whose id could equal a core number.

- Community
  - `Modularity::getQuality` uses the directed modularity of Leicht and Newman for directed graphs: the expected coverage of a community is the product of its out- and in-volume divided by the squared total edge weight. Before, it used the squared out-volume, so the values for directed graphs change. Undirected graphs are not affected.
  - `Coverage`, `Conductance`, `JaccardMeasure`, `NMIDistance` and `IntrapartitionDensity` throw `std::invalid_argument` for a partition that leaves a node of the graph unassigned. Before, they read or wrote out of bounds.
  - `Conductance::getQuality` accepts any two subset ids and throws `std::invalid_argument` unless the partition has exactly two non-empty subsets. Before, it worked only with the subset ids 0 and 1.
  - `NMIDistance::getDissimilarity` returns 0 for an empty graph. Before, it returned NaN.
  - `GraphClusteringTools::getImbalance` throws `std::runtime_error` for a partition without subsets. Before, it crashed.

- Flow
  - `Dinic` throws `std::invalid_argument` (Python: `ValueError`) for invalid arguments instead of `std::runtime_error` (Python: `RuntimeError`). To migrate, catch `std::invalid_argument` or `ValueError` instead.
  - `Dinic::run()` throws `std::invalid_argument` if a capacity is infinite or NaN. Before, it accepted such capacities.
  - `Dinic` counts the capacity of each parallel edge. Before, it saw only one of the parallel edges between two nodes.
  - `SuccessiveShortestPathMinCostFlow::run()` ignores edges with capacity 0 when it looks for a negative-cost cycle. Before, it threw `std::runtime_error` for a negative-cost cycle that no flow can use.

- Generators
  - `ErdosRenyiGenerator` generates the same graph for a seed whatever the number of threads. The graphs that a seed generates differ from those of earlier versions.
  - Unweighted `RmatGenerator::generate()` throws `std::runtime_error` if the requested number of edges exceeds the number of distinct edges of the graph. Before, it looped forever.
  - `HyperbolicGenerator` and `DynamicHyperbolicGenerator` throw `std::runtime_error` if the requested average degree cannot be reached. Before, they looped forever.

- Graph
  - `Graph::removeNode` throws `std::invalid_argument` (Python: `ValueError`) for an out-of-range or deleted node, and `Graph::restoreNode` for an out-of-range or existing node. Before, release builds corrupted the node count. As a consequence, `GraphTools::subgraphFromNodes` without compaction throws for a node that is listed twice. `DHBGraph::removeNode` does not have this check.
  - `GraphTools::randomNodes` throws `std::invalid_argument` if more nodes are requested than the graph has. Before, it looped forever.
  - `Traversal::DijkstraFrom` throws `std::runtime_error` for a source that is not a node of the graph.

- GML I/O
  - `GMLGraphReader` now reads edge `weight` attributes and returns a weighted graph when they are present. Previously all weights were dropped. Reading a GML file throws `std::runtime_error` if an edge `weight` is not a finite number: `nan`, `inf`, a value that does not parse (such as `abc`), or a value out of range (such as `1e400`).
  - `GMLGraphWriter` now writes edge `weight` attributes for weighted graphs.

- I/O
  - `PartitionReader::read` throws `std::runtime_error` for a cluster id that is not a number, is negative but not `-1`, or does not fit into `index`, and for an empty line. Before, it read such a line as `std::atoi` parsed it. A line `-1` still leaves its node unassigned.
  - `LineFileReader::read` no longer appends an empty line after the last line break of a file, and returns an empty list for an empty file. Blank lines inside the file are kept.
  - `EdgeListReader` returns a weighted graph if any line has a weight, and gives weight 1 to the lines without one. Before, it looked only at the first edge line. It throws `std::runtime_error` for an edge line without a target, a node id below the first node, and a node id or node count that does not fit the node type, and `std::invalid_argument` for a negative first node.
  - `EdgeListPartitionReader` throws `std::runtime_error` for a malformed line and a node id below the first node. Before, it read out of bounds or looped forever.
  - Python: the default separator of `graphio.EdgeListPartitionReader` is a tab, as documented. Before, it was an apostrophe.
  - `NetworkitBinaryReader` throws `std::runtime_error` for truncated or inconsistent data, and for version 4 files in which deleted nodes have neighbors. Before, it read out of bounds or returned an incomplete graph. Graphs with edge ids that it reads have an `upperEdgeIdBound()` one past the largest edge id, as the written graph. Before, it was one less.
  - `SNAPGraphReader` throws `std::runtime_error` for a negative or out-of-range node id, `RBMatrixReader` for a malformed header, and `DibapGraphReader` for a negative vertex count.
  - `ThrillGraphBinaryReader` reads an empty file as an empty graph, and throws `std::runtime_error` for a file that ends in the middle of a row. Before, both threw `std::ios_base::failure`.
  - Python: `graphio.readMat` returns a weighted graph with the stored weights if any of them differs from 1. Before, it dropped the weights. `MatWriter.write` uses the key given to the constructor when no key is passed. Before, it used `G`.

- Link prediction
  - `ROCMetric` and `PrecisionRecallMetric` place thresholds only between predictions with different scores, so tied predictions count as a whole, and keep all points of the curve. The areas under the curves change: they no longer depend on node ids for tied scores, and the ROC area equals the Mann-Whitney statistic, as in `sklearn.metrics.roc_auc_score`.

- Numerics
  - `DiagonalPreconditioner` throws `std::invalid_argument` for a matrix that is not square and for a right-hand side of the wrong dimension.

- Profiling
  - `Stat` returns NaN as the interquartile mean of a sample that contains NaN. Before, the result depended on where sorting left the NaN values.
  - `Stat.run` raises `ValueError` for an empty sample. Before, it raised `IndexError`.

- SCD
  - `ApproximatePageRank` and the selective community detectors throw `std::invalid_argument` (Python: `ValueError`) for a seed that is not a node of the graph. Before, they had undefined behavior.

- Stats
  - `stats.gini` returns 0.0 for empty or all-zero input, and raises `ValueError` for non-zero values that sum to zero. Before, both raised `ZeroDivisionError`.

## Changes in NetworKit 11.0

### Function/Class removed

- Components
  - `ParallelConnectededComponents::runSequential()`

- Distance
  - `BidirectionalBFS::getHops()`

- Dynamics
  - `GraphEvent::compare()`
  - `GraphEvent::equal()`

- Graph
  - `GraphBuilder::toGraph()`
  - `Sampling` (including all functions)

- Sparsification
  - `SimmelianScore::matchNeighbors()`

### Changes in Python interface

- The following modules are removed: `csbrige`, `dynamic`, `GEXFIO`, `GraphMLIO`, `partitioning`, `sampling`, `stopwatch`, `viztasks`, `workflows`

- Removed functions and classes from C++ are also removed in the Python interface

- graphtools
  - `subgraphFromNodes()` does not anymore support named parameters `includeOutNeighbors` and `includeInNeighbors`. Use `subgraphAndNeighborsFromNodes` instead for the same functionality.

- helpers
  - `sorted()` is removed. Use the native Python `sorted()` function instead

## Changes in NetworKit 9.0

### Namespace members removed
  - NetworKit
    - `localNodeCategories` is removed. This variable did not have any functionality.


## Changes in NetworKit 8.0

### Function/Class removed

- Aux
  - `Parrallelism::enableNestedParallelism()` 

- Centrality
  - Remark: The implementation of `TopHarmonicCloseness` was reworked entirely. In the new version all formerly `protected` functions are removed. The `public` API has not changed.
  - `TopHarmonicCloseness::BFSbound()`
  - `TopHarmonicCloseness::BFScut()`
  - `TopHarmonicCloseness::computeReachableNodesDirected()`
  - `TopHarmonicCloseness::computeReachableNodesUndirected()`
  - `TopHarmonicCloseness::init()`
  - `Centrality::scores( bool moveOut )`

- Components
  - Remark: The recursive version of `StronglyConnectedComponents` is removed. To call the algorithm use `StronglyConnectedComponents::run()`.
  - `StronglyConnectedComponents::runIteratively()`
  - `StronglyConnectedComponents::runRecursively()`
  - `StronglyConnectedComponents::StronglyConnectedComponents( Graph const& G, bool iterativeAlgo )`

- In class `Graph` quite some functions are removed with release of 8.0. They are now mostly available via `GraphTools`:
  - `Graph::append()`
  - `Graph::copyNodes()`
  - `Graph::density()`
  - `Graph::edges()`
  - `Graph::maxDegree()`
  - `Graph::maxDegreeIn()`
  - `Graph::maxWeightedDegree()`
  - `Graph::maxWeightedDegreeIn()`
  - `Graph::merge()`
  - `Graph::neighbors()`
  - `Graph::nodes()`
  - `Graph::randomEdge()`
  - `Graph::randomEdges()`
  - `Graph::randomNeighbor()`
  - `Graph::randomNode()`
  - `Graph::removeEdgesFromIsolatedSet()`
  - `Graph::size()`
  - `Graph::subgraphFromNodes()`
  - `Graph::toString()`
  - `Graph::toUndirected()`
  - `Graph::toUnweighted()`
  - `Graph::transpose()`
  - `Graph::typ()`
  - `Graph::volume()`


### Function/Class declaration changed

- Distances
  - `SSSP::getDistances( bool moveOut )` to `SSSP::getDistances()`
  - `SSSP::getNodesSortedByDistance( bool moveOut )` to `SSSP::getNodesSortedByDistance()`


### Function/Class now deprecated

- Randomization
  - `GlobalTradeSequence.hpp` is now deprecated

### Changes in Python interface

- components
  - `StronglyConnectedComponents` no longer supports recursive solving strategy.
- engineering
  - `enableNestedParallelism()` is no longer available
- graph
  - The following functions are removed from the `graph`-module. Most of them are available now from the `graphtools`-module:
  `append()`, `copyNodes()`, `density()`, `edges()`, `inNeighbors`, `maxDegree()`, `maxDegreeIn()`, `maxWeightedDegree()`, `maxWeightedDegreeIn()`, `merge()`, `neighbors()`, `randomEdge()`, `randomEdges()`, `randomNeighbor()`, `randomNode()`, `removeEdgesFromIsolatedSet()`, `size()`, `subgraphFromNodes()`, `toString()`, `toUndirected()`, `toUnweighted()`, `transpose()`, `typ()`, `volume()`


## Changes in NetworKit 7.0

### Function/Class removed

- Centrality
  - `ApproximatePageRank::push()`


### Function/Class declaration changed

- Distance
  - `SSSP::getPredecessors()` now returns `const std::vector<node>&` instead of `std::vector<node>`


### Changes in Python interface

- `runIteratively()` and `runRecursively()` are removed from `StronglyConnectedComponents`. The default option is now to run in iterative mode. If the (now deprecated) recursive algorithm should be used, the constructor can be called accordingly.
