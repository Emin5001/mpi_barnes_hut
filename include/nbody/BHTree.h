/**
 * @file    BHTree.h
 * @brief   Export of BHTree class
 * 
 */
#pragma once

// Std libs
#include <vector>
#include <array>
#include <memory>
#include <tuple>

// Used in MPI Struct definition
#define NUM_BODY_CONTIGIOUS_SECTIONS   (2)
#define NUM_FORCE_CONTIGIOUS_SECTIONS  (2)

// Defines a Body
struct Body {
    float px, py;           // Position (X, Y) of the Body
    float vx, vy;           // Velocity (X, Y) of the Body
    float mass{};           // Mass of the Body
    int   index{};          // Index of Body from input file
};

/**
 * The BHTree (Barnes-Hut Tree) is a Quad-Tree, so each node has 4 child nodes.
 * For semantics, these will be called NW, NE, SW, and SE, while in practice they
 * are implemented as a List of nodes.
 */
struct BHNode {
    float totalMass{};                               // Total mass of the Node (includes Bodies under this node)
    float centerOfMassX{}, centerOfMassY{};          // Center of mass of the BHNode
    Body* body = nullptr;                            // Either has a Body (if this is an external node w/ a Body), or is a nullptr
    std::array<std::unique_ptr<BHNode>, 4> children; // NW, NE, SW, SE child nodes - in that order.

    // Bounds so the BHNode can determine what child to put the Body into
    float minX{};
    float minY{};
    float sideLength{};
};

/**
 * Represents the Force that can act on a given Body.
 */
struct Force {
    float x{};
    float y{};
};


class BHTree {
public:
    BHTree(double theta) : theta(theta) {};
    
    BHNode* get_root() { return root.get(); }
    const BHNode* get_root() const { return root.get(); }
    void build(std::vector<Body>& bodies);
    void target_order(const std::vector<Body>& bodies, int first, int last,
                      std::vector<int>& order) const;
    void leapfrog_verlet_integration(Body& body, Force force, double timestemp);
    Force get_forces_on_body(Body& body);
    
private:
    std::unique_ptr<BHNode> root;
    double theta;
    void insert(BHNode& node, Body& body);
    Force forces_on_body_helper(Body& body, BHNode* node);
    void target_order_helper(const BHNode* node, const Body* base,
                             int first, int last, std::vector<int>& order) const;
};
