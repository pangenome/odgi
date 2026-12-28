#include "catch.hpp"

#include "algorithms/depth.hpp"
#include "odgi.hpp"

#include <vector>

namespace odgi {
namespace unittest {

using namespace handlegraph;

static void add_path(graph_t& graph, const std::string& name, const std::vector<handle_t>& handles) {
    auto path = graph.create_path_handle(name);
    for (uint64_t i = 0; i < handles.size(); ++i) {
        if (i) graph.create_edge(handles[i - 1], handles[i]);
        graph.append_step(path, handles[i]);
    }
}

static void destroy_edges(graph_t& graph, const std::vector<edge_t>& edges) {
    graph.clear_paths();
    for (auto& edge : edges) {
        graph.destroy_edge(edge);
    }
}

TEST_CASE("Edge depth limits count both orientations of an edge", "[prune][depth]") {
    graph_t graph;
    auto a = graph.create_handle("A");
    auto b = graph.create_handle("C");
    auto c = graph.create_handle("G");
    // a-b is crossed once in each direction, b-c is only crossed in reverse
    add_path(graph, "forward", {a, b});
    add_path(graph, "reverse", {graph.flip(c), graph.flip(b), graph.flip(a)});

    SECTION("minimum depth") {
        destroy_edges(graph, algorithms::find_edges_exceeding_depth_limits(graph, 2, 0));
        REQUIRE(graph.has_edge(a, b));
        REQUIRE_FALSE(graph.has_edge(b, c));
    }
    SECTION("maximum depth") {
        destroy_edges(graph, algorithms::find_edges_exceeding_depth_limits(graph, 0, 1));
        REQUIRE_FALSE(graph.has_edge(a, b));
        REQUIRE(graph.has_edge(b, c));
    }
}

TEST_CASE("Edge depth limits count an inverting self loop once", "[prune][depth]") {
    graph_t graph;
    auto a = graph.create_handle("A");
    add_path(graph, "hairpin", {a, graph.flip(a)});
    REQUIRE(algorithms::find_edges_exceeding_depth_limits(graph, 2, 0).size() == 1);
    REQUIRE(algorithms::find_edges_exceeding_depth_limits(graph, 0, 1).empty());
}

TEST_CASE("A minimum edge depth removes edges that no path uses", "[prune][depth]") {
    graph_t graph;
    auto a = graph.create_handle("A");
    auto b = graph.create_handle("C");
    auto c = graph.create_handle("G");
    add_path(graph, "path", {a, b, c});
    graph.create_edge(a, c);

    destroy_edges(graph, algorithms::find_edges_exceeding_depth_limits(graph, 1, 0));
    REQUIRE(graph.has_edge(a, b));
    REQUIRE(graph.has_edge(b, c));
    REQUIRE_FALSE(graph.has_edge(a, c));
}

TEST_CASE("Best edges are ranked over both orientations and ties", "[prune][depth]") {
    graph_t graph;
    auto a = graph.create_handle("A");
    std::vector<handle_t> targets;
    for (const auto& sequence : {"C", "G", "T", "N"}) {
        targets.push_back(graph.create_handle(sequence));
    }
    // the first three edges are tied at one path each, the last has two paths in reverse
    for (uint64_t i = 0; i < 3; ++i) {
        add_path(graph, "forward" + std::to_string(i), {a, targets[i]});
    }
    for (uint64_t i = 0; i < 2; ++i) {
        add_path(graph, "reverse" + std::to_string(i), {graph.flip(targets[3]), graph.flip(a)});
    }

    destroy_edges(graph, algorithms::keep_mutual_best_edges(graph, 1));
    REQUIRE(graph.get_degree(a, false) == 1);
    REQUIRE(graph.has_edge(a, targets[3]));
}

}
}
