#include "visualization.h"
#include "defines.h"

#include <GL/glew.h>
#include <GLFW/glfw3.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace {

float window_coordinate(float position) {
    return 2.0f * (position - MIN_BOUNDARY_X_Y) /
           (MAX_BOUNDARY_X_Y - MIN_BOUNDARY_X_Y) - 1.0f;
}

void draw_particle_2d(const Body& body, float radius, int galaxy) {
    constexpr int segments = 20;
    constexpr float pi = 3.14159265358979323846f;
    float x = window_coordinate(body.px);
    float y = window_coordinate(body.py);

    if (galaxy == 0) {
        glColor3f(0.2f, 0.75f, 1.0f);
    } else {
        glColor3f(1.0f, 0.0f, 0.0f);
    }
    glBegin(GL_TRIANGLE_FAN);
    glVertex2f(x, y);
    for (int k = 0; k <= segments; ++k) {
        float angle = 2.0f * pi * k / segments;
        glVertex2f(x + radius * std::cos(angle), y + radius * std::sin(angle));
    }
    glEnd();
}

}

Visualization::Visualization(const std::vector<Body>& initialBodies) {
    const Body* firstCore = nullptr;
    const Body* secondCore = nullptr;
    for (const Body& body : initialBodies) {
        if (body.mass == BODY_NOT_IN_BOUNDS) continue;
        if (firstCore == nullptr || body.mass > firstCore->mass) {
            secondCore = firstCore;
            firstCore = &body;
        } else if (secondCore == nullptr || body.mass > secondCore->mass) {
            secondCore = &body;
        }
    }
    for (const Body& body : initialBodies) {
        int galaxy = 0;
        if (firstCore && secondCore) {
            double firstDistance = std::hypot(double(body.px) - firstCore->px,
                                              double(body.py) - firstCore->py);
            double secondDistance = std::hypot(double(body.px) - secondCore->px,
                                               double(body.py) - secondCore->py);
            galaxy = secondDistance < firstDistance ? 1 : 0;
        }
        galaxyByBody.emplace(body.index, galaxy);
    }

    if (!glfwInit()) {
        throw std::runtime_error("Failed to initialize GLFW");
    }

    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 2);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 1);
    window = glfwCreateWindow(600, 600, "Simulation", nullptr, nullptr);
    if (window == nullptr) {
        glfwTerminate();
        throw std::runtime_error("Failed to open GLFW window");
    }

    glfwMakeContextCurrent(window);
    glewExperimental = GL_TRUE;
    if (glewInit() != GLEW_OK) {
        glfwDestroyWindow(window);
        glfwTerminate();
        throw std::runtime_error("Failed to initialize GLEW");
    }

    glfwSetInputMode(window, GLFW_STICKY_KEYS, GLFW_TRUE);
    glfwSwapInterval(1);
    glClearColor(0.0f, 0.0f, 0.0f, 1.0f);
}

Visualization::~Visualization() {
    glfwDestroyWindow(window);
    glfwTerminate();
}

void Visualization::set_progress(int step, int totalSteps) {
    std::string title = "Simulation - step " + std::to_string(step) +
                        " / " + std::to_string(totalSteps);
    glfwSetWindowTitle(window, title.c_str());
}

bool Visualization::draw(const std::vector<Body>& bodies) {
    glfwPollEvents();
    if (glfwWindowShouldClose(window) ||
        glfwGetKey(window, GLFW_KEY_ESCAPE) == GLFW_PRESS) {
        return false;
    }

    int width{}, height{};
    glfwGetFramebufferSize(window, &width, &height);
    int side = std::min(width, height);
    glViewport((width - side) / 2, (height - side) / 2, side, side);
    glMatrixMode(GL_PROJECTION);
    glLoadIdentity();
    glMatrixMode(GL_MODELVIEW);
    glLoadIdentity();
    glClear(GL_COLOR_BUFFER_BIT);

    auto activeCount = std::count_if(bodies.begin(), bodies.end(), [](const Body& body) {
        return body.mass != BODY_NOT_IN_BOUNDS;
    });
    float radius = std::clamp(0.12f / std::sqrt(std::max(1.0f, float(activeCount))),
                             0.003f, 0.012f);
    for (const Body& body : bodies) {
        if (body.mass != BODY_NOT_IN_BOUNDS) {
            draw_particle_2d(body, radius, galaxyByBody.at(body.index));
        }
    }

    glfwSwapBuffers(window);
    return true;
}

void Visualization::wait_until_closed(const std::vector<Body>& bodies) {
    glfwSetWindowTitle(window, "Simulation - finished (Escape to close)");
    while (draw(bodies)) {
        glfwWaitEventsTimeout(0.1);
    }
}
