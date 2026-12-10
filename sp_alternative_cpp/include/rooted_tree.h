#pragma once
#include "node.h"
#include "unrooted_tree.h"
#include "enums.h"
#include <vector>
#include <unordered_map>
#include <string>
#include <deque>

struct RootingPoint {
    int start_id;
    int end_id;
    double dist_from_start;
    double dist_from_end;
    double longest_dist; // used for shallowest tree comparison
};


class RootedTree {
public:
    Node* root;
    std::vector<unique_ptr<Node>> all_nodes;
    std::set<std::string> keys;
    std::unordered_map<std::string, double> seq_weight_dict;

    //RootedTree(Node* root, const std::vector<Node*>& all_nodes, const std::set<std::string>& keys);
    RootedTree(Node* r, std::vector<std::unique_ptr<Node>> nodes, const std::set<std::string>& k);

    RootedTree(const UnrootedTree& unrooted, RootingPoint rp);

    // After re-rooting, nodes whose orientation flipped keep their old keys; recompute them bottom-up.
    void refresh_keys(Node* node);
    // ClustalW: each branch length is shared equally among the leaves below it.
    void calc_clustal_w(Node* node, double parent_w);
    void calc_seq_w();

    string get_newick(Node* node) const;
    string print_newick() const;
    set<string> get_my_keys_set(Node* node) const;
    int get_my_children_count(Node* node) const;
};



// Helper free functions
RootingPoint calc_mid_point(const UnrootedTree& unrooted);
std::vector<RootingPoint> calc_min_differential_sum(const UnrootedTree& unrooted);
double sum_bl_up_to_node_id(Node* origin, int dest_id, const std::vector<Node*>& all_nodes);
RootingPoint calc_potential_root_on_branch(double bl, double w_to_orig, double w_to_dest,
                                            double delta, int origin, int dest, double min_bl);

RootingPoint find_shallowest_tree(
    const UnrootedTree& ut,
    const std::vector<RootingPoint>& rooting_points);

RootingPoint get_rooting_point(RootingMethods rooting_method, const UnrootedTree& unrooted);


double longest_dist_from_virtual_root(
    const UnrootedTree& tree,
    Node* start,
    Node* end,
    double d_start,
    double d_end);