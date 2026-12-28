#include "depth.hpp"

namespace odgi {
namespace algorithms {

std::vector<handle_t> find_handles_exceeding_depth_limits(const MutablePathDeletableHandleGraph& graph, uint64_t min_depth, uint64_t max_depth) {
    std::vector<handle_t> handles;
    graph.for_each_handle([&](const handle_t& handle) {
            uint64_t step_count = graph.steps_of_handle(handle).size();
            if (min_depth && step_count < min_depth || max_depth && step_count > max_depth) {
                handles.push_back(handle);
            }
        });
    return handles;
}

static bool edge_less(const edge_t& a, const edge_t& b) {
    return std::make_pair(as_integer(a.first), as_integer(a.second))
        < std::make_pair(as_integer(b.first), as_integer(b.second));
}

/// Count how many path steps cross each edge on the two sides of a node (in its forward orientation).
/// Edges that no path uses are listed with a depth of 0.
static void count_edge_depths(const MutablePathDeletableHandleGraph& graph, const handle_t& handle,
                              hash_map<handle_t, uint64_t>& nexts, hash_map<handle_t, uint64_t>& prevs) {
    graph.follow_edges(handle, false, [&](const handle_t& next) { nexts[next] = 0; });
    graph.follow_edges(handle, true, [&](const handle_t& prev) { prevs[prev] = 0; });
    graph.for_each_step_on_handle(handle, [&](const step_handle_t& step) {
            const handle_t here = graph.get_handle_of_step(step);
            // a step in reverse leaves the node through its left side and enters it through its right side
            const bool is_rev = graph.get_is_reverse(here);
            if (graph.has_next_step(step)) {
                const handle_t next = graph.get_handle_of_step(graph.get_next_step(step));
                ++(is_rev ? prevs[graph.flip(next)] : nexts[next]);
            }
            if (graph.has_previous_step(step)) {
                const handle_t prev = graph.get_handle_of_step(graph.get_previous_step(step));
                // an edge between a node and its own flip was already counted from the previous step
                if (prev != graph.flip(here)) {
                    ++(is_rev ? nexts[graph.flip(prev)] : prevs[prev]);
                }
            }
        });
}

/// The same edge can be written in two ways, choose one of them
static edge_t canonical_edge(const MutablePathDeletableHandleGraph& graph, const handle_t& left, const handle_t& right) {
    const edge_t edge = std::make_pair(left, right);
    const edge_t flipped = std::make_pair(graph.flip(right), graph.flip(left));
    return edge_less(flipped, edge) ? flipped : edge;
}

static void sort_and_deduplicate(std::vector<edge_t>& edges) {
    std::sort(edges.begin(), edges.end(), edge_less);
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
}

std::vector<edge_t> find_edges_exceeding_depth_limits(const MutablePathDeletableHandleGraph& graph, uint64_t min_depth, uint64_t max_depth) {
    std::vector<edge_t> edges;
    graph.for_each_handle([&](const handle_t& handle) {
            hash_map<handle_t, uint64_t> nexts;
            hash_map<handle_t, uint64_t> prevs;
            count_edge_depths(graph, handle, nexts, prevs);
            for (auto& n : nexts) {
                const uint64_t& path_cov = n.second;
                if (min_depth && path_cov < min_depth || max_depth && path_cov > max_depth) {
                    edges.push_back(canonical_edge(graph, handle, n.first));
                }
            }
            for (auto& p : prevs) {
                const uint64_t& path_cov = p.second;
                if (min_depth && path_cov < min_depth || max_depth && path_cov > max_depth) {
                    edges.push_back(canonical_edge(graph, p.first, handle));
                }
            }
        });
    sort_and_deduplicate(edges);
    return edges;
}

std::vector<edge_t> keep_mutual_best_edges(const MutablePathDeletableHandleGraph& graph, uint64_t n_best) {
    std::vector<edge_t> edges;
    // deepest first, ties are broken in the same way at both ends of an edge
    auto drop_all_but_best =
        [&](std::vector<std::pair<uint64_t, edge_t>>& ranked) {
            std::sort(ranked.begin(), ranked.end(), [](const std::pair<uint64_t, edge_t>& a, const std::pair<uint64_t, edge_t>& b) {
                    return a.first != b.first ? a.first > b.first : edge_less(a.second, b.second);
                });
            for (uint64_t i = n_best; i < ranked.size(); ++i) {
                edges.push_back(ranked[i].second);
            }
        };
    graph.for_each_handle([&](const handle_t& handle) {
            hash_map<handle_t, uint64_t> nexts;
            hash_map<handle_t, uint64_t> prevs;
            count_edge_depths(graph, handle, nexts, prevs);
            std::vector<std::pair<uint64_t, edge_t>> ranked;
            for (auto& n : nexts) {
                ranked.push_back(std::make_pair(n.second, canonical_edge(graph, handle, n.first)));
            }
            drop_all_but_best(ranked);
            ranked.clear();
            for (auto& p : prevs) {
                ranked.push_back(std::make_pair(p.second, canonical_edge(graph, p.first, handle)));
            }
            drop_all_but_best(ranked);
        });
    sort_and_deduplicate(edges);
    return edges;
}

void for_each_path_range_depth(const PathHandleGraph& graph,
                               const std::vector<path_range_t>& _path_ranges,
                               const std::vector<bool>& paths_to_consider,
                               const std::function<void(const path_range_t&, const double&)>& func) {
	const uint64_t shift = graph.min_node_id();
    // are we subsetting?
    const bool subset_paths = !paths_to_consider.empty();
    // sort path ranges
    std::vector<const path_range_t*> path_ranges;
    for (auto& p : _path_ranges) {
        path_ranges.push_back(&p);
    }
    std::sort(path_ranges.begin(),
              path_ranges.end(),
              [&](const path_range_t* a,
                  const path_range_t* b) {
                  return std::tie(as_integer(a->begin.path), a->begin.offset, a->end.offset, a->begin.is_rev)
                      < std::tie(as_integer(b->begin.path), b->begin.offset, b->end.offset, b->begin.is_rev);
              });
    // order our path ranges
    std::vector<std::pair<std::vector<const path_range_t*>::const_iterator,
                          std::vector<const path_range_t*>::const_iterator>> paths_todo;
    auto p = path_ranges.begin();
    while (p != path_ranges.end()) {
        auto n = p; ++n;
        while (n != path_ranges.end()
               && (*n)->begin.path == (*p)->begin.path) {
            ++n;
        }
        paths_todo.push_back(std::make_pair(p, n));
        p = n;
    }
    // precompute depths for all handles in parallel
    std::vector<uint64_t> depths(graph.max_node_id() - shift + 1);
    graph.for_each_handle(
        [&](const handle_t& h) {
            auto id = graph.get_id(h);
            auto& d = depths[id - shift];
            if (subset_paths) {
                graph.for_each_step_on_handle(
                    h,
                    [&](const step_handle_t &s) {
                        if (paths_to_consider[as_integer(graph.get_path_handle_of_step(s))]) {
                            ++d;
                        }
                    });
            } else {
                d = graph.get_step_count(h);
            }
        }, true);
    // dip into the path ranges, for each
#pragma omp parallel for schedule(dynamic,1)
    for (auto& p : paths_todo) {
        auto& path = (*p.first)->begin.path;
        std::vector<std::pair<const path_range_t*, uint64_t>> active_ranges;
        auto range_itr = p.first;
        auto ranges_end = p.second;
        uint64_t offset = 0;
        graph.for_each_step_in_path(
            path,
            [&](const step_handle_t& step) {
                // understand our context
                handle_t handle = graph.get_handle_of_step(step);
                auto node_length = graph.get_length(handle);
                auto node_end = offset + node_length;
                // remove non-active ranges and call callbacks
                active_ranges.erase(
                    std::remove_if(active_ranges.begin(),
                                   active_ranges.end(),
                                   [&](auto& r) {
                                       if (r.first->end.offset <= offset) {
                                           func(*r.first,
                                                (double)r.second /
                                                (double)(r.first->end.offset
                                                         - r.first->begin.offset));
                                           return true;
                                       } else {
                                           return false;
                                       }
                                   }),
                    active_ranges.end());
                // find ranges that start in this node, and add them to active ranges
                while (range_itr != ranges_end
                       && (*range_itr)->begin.offset < node_end
                       && (*range_itr)->begin.offset >= offset) {
                    active_ranges.push_back(std::make_pair(*range_itr++, 0));
                }
                // compute coverage on node
                auto& d = depths[graph.get_id(handle) - shift];
                // add coverage to active ranges
                for (auto& r : active_ranges) {
                    auto l = node_length;
                    if (r.first->begin.offset > offset) {
                        l -= r.first->begin.offset - offset;
                    }
                    if (r.first->end.offset < node_end) {
                        l -= node_end - r.first->end.offset;
                    }
                    r.second += (d * l);
                }
                // to node end
                offset = node_end;
            });
        // clear out any ranges that are still active at the end
        for (auto& r : active_ranges) {
            func(*r.first,
                 (double)r.second /
                 (double)(r.first->end.offset
                          - r.first->begin.offset));
        }
    }
}

}
}
