#pragma once

#include "BHTree.h"
#include <unordered_map>

struct GLFWwindow;

class Visualization {
public:
    explicit Visualization(const std::vector<Body>& initialBodies);
    ~Visualization();

    void set_progress(int step, int totalSteps);
    // Returns false when the window is closed or Escape is pressed.
    bool draw(const std::vector<Body>& bodies);
    void wait_until_closed(const std::vector<Body>& bodies);

private:
    GLFWwindow* window{nullptr};
    std::unordered_map<int, int> galaxyByBody;
};
