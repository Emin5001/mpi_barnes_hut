/**
 * @file    BHTree.cpp
 * @brief   Implements the Barnes-Hut Tree (a Quad-Tree).
 */
// Internal modules
#include "BHTree.h"
#include "defines.h"
#include "utils.h"

// Std libs
#include <array>
#include <memory>
#include <algorithm>
#include <cmath>

/**
 * Build the BHTree from the vector of Bodies given by input
 */
void BHTree::build(std::vector<Body>& bodies) {
    BHTree::root.reset();

    if (bodies.empty()) {
        return;
    }

    // setup root node
    BHTree::root = std::make_unique<BHNode>();
    BHTree::root->minX = MIN_BOUNDARY_X_Y;
    BHTree::root->minY = MIN_BOUNDARY_X_Y;
    BHTree::root->sideLength = MAX_BOUNDARY_X_Y - MIN_BOUNDARY_X_Y;
    
    // iteratively build the tree
    for (Body& body : bodies) {
        if (BODY_NOT_IN_BOUNDS == body.mass) {
            continue;
        }

        insert(*(BHTree::root), body);
    }

    return;
}

/**
 * Externally available function that allows the bodies to be re-ordered spatially
 */
void BHTree::target_order(const std::vector<Body>& bodies, int first, int last,
                          std::vector<int>& order) const {
    order.clear();
    if (first == last || bodies.empty()) {
        return;
    } 
    target_order_helper(root.get(), bodies.data(), first, last, order);
}

/**
 * Private recursive helper function to reorder the given list of bodies for spatial optimization
 */
void BHTree::target_order_helper(const BHNode* node, const Body* base,
                                 int first, int last, std::vector<int>& order) const {
    if (node == nullptr) {
        return;
    }

    if (node->body != nullptr) {
        const auto offset = node->body - base;
        if (offset >= first && offset < last) order.push_back(static_cast<int>(offset));
        return;
    }

    // group nearby bodies together
    for (const auto& child : node->children) {
        target_order_helper(child.get(), base, first, last, order);
    }
}

/**
 * Private recursive helper function to insert the Body into the BHTree.
 */
void BHTree::insert(BHNode& node, Body& body) {
    if (node.children[0] != nullptr) {
        // If node is an internal node, update center-of-mass and total mass of node.
        // Recursively insert the body into appropriate quadrant.
        float newMass = node.totalMass + body.mass;
        node.centerOfMassX = (((node.centerOfMassX * node.totalMass) + (body.px * body.mass)) / newMass);
        node.centerOfMassY = (((node.centerOfMassY * node.totalMass) + (body.py * body.mass)) / newMass);
        node.totalMass = newMass;

        float midpointX = node.minX + node.sideLength / 2;
        float midpointY = node.minY + node.sideLength / 2;

        int quadrant = get_insertion_quadrant(body, midpointX, midpointY);
        
        insert(*(node.children[quadrant]), body);
    } else if (node.body != nullptr) {
        // If node is an occupied leaf, kick off subdivision. Insert the body parameter
        // and the body already stored into the node as childrens of this node

        float midpointX = node.minX + node.sideLength / 2;
        float midpointY = node.minY + node.sideLength / 2;

        // Create all possible children nodes and assign boundary variables to them.
        float halfSide = node.sideLength / 2;
        for (auto& child : node.children) {
            child = std::make_unique<BHNode>();
            child->sideLength = halfSide;
        }

        node.children[NW_NODE]->minX = node.minX;
        node.children[NW_NODE]->minY = midpointY;

        node.children[NE_NODE]->minX = midpointX;
        node.children[NE_NODE]->minY = midpointY;

        node.children[SW_NODE]->minX = node.minX;
        node.children[SW_NODE]->minY = node.minY;

        node.children[SE_NODE]->minX = midpointX;
        node.children[SE_NODE]->minY = node.minY;

        // Move the existing body down; this node already counts its mass.
        Body* existingBody = node.body;
        node.body = nullptr;
        int quadrant = get_insertion_quadrant(*existingBody, midpointX, midpointY);
        insert(*node.children[quadrant], *existingBody);

        // Now this is an internal node. Re-enter that case to count the new
        // body exactly once in the parent's summary and route it to a child.
        insert(node, body);

    } else {
        // If node does not contain a body, put the new body here
        node.body = &body;
        node.totalMass = body.mass;
        node.centerOfMassX = body.px;
        node.centerOfMassY = body.py;
    }

    return;
}

/**
 * Calculate the Fx and Fy gravitational forces acting on this body.
 * 
 * Use MAC to estimate a subtree of bodies
 */
Force BHTree::get_forces_on_body(Body& body) {
    return forces_on_body_helper(body, BHTree::root.get());
}

/**
 * Helper function to recursively calculate the gravitational forces acting on a body.
 */
Force BHTree::forces_on_body_helper(Body& body, BHNode* node) {
    if (nullptr == node) {
        return {};
    }

    bool isLeaf = node->children[0] == nullptr;

    if (isLeaf) {
        // A body cannot exert external gravitational force onto itself
        if ((node->body == nullptr)
            || (node->body->index == body.index)) {
            return {};
        }

        // If current node is an external node, calculate the force
        // exerted by the current node on body
        return calculate_gravitational_force(
            node->body->px, node->body->py,
            body.px, body.py,
            node->body->mass, body.mass);
    }

    // Handle internal nodes
    double distance = std::max(
        (double) std::hypot(
            node->centerOfMassX - body.px,
            node->centerOfMassY - body.py),
        DIST_RLIMIT);

    float mac_threshhold = node->sideLength / distance;
    bool should_treat_as_one_body = mac_threshhold < BHTree::theta;

    float Fx{}, Fy{};

    if (should_treat_as_one_body) {
        // If the MAC calculation is under the theta threshhold, we can treat
        // this subtree as one body.
        return calculate_gravitational_force(
            node->centerOfMassX, node->centerOfMassY,
            body.px, body.py,
            node->totalMass, body.mass);
    } else {
        // Recursion, baby
        for (auto& child : node->children) {
            Force child_force = forces_on_body_helper(body, child.get());

            Fx += child_force.x;
            Fy += child_force.y;
        }
    }

    return {Fx, Fy};
}

/**
 * Perform leapfrop_verlet_integration on this Body.
 */
void BHTree::leapfrog_verlet_integration(Body& body, Force force, double timestep) {
    float ax = force.x / body.mass;
    float ay = force.y / body.mass;

    // Update positional (x, y) coordinates
    body.px = body.px + body.vx * timestep + (0.5 * ax * std::pow(timestep, 2));
    body.py = body.py + body.vy * timestep + (0.5 * ay * std::pow(timestep, 2));

    // Update velocity (x, y) vector
    body.vx = body.vx + ax * timestep;
    body.vy = body.vy + ay * timestep;
}
