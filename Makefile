CXX = mpic++
CPPFLAGS += -Isrc -Iinclude -Iinclude/nbody -Iexternal
# Optional compile-time optimization flags.
CPPFLAGS += $(OPTFLAGS)
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -Wpedantic

BIN_DIR := bin
TARGET := $(BIN_DIR)/nbody
BUILD_DIR := build
UNAME_S := $(shell uname -s)
SOURCES := $(filter-out src/visualization.cpp,$(wildcard src/*.cpp))

ifeq ($(UNAME_S),Darwin)
SOURCES += src/visualization.cpp
CPPFLAGS += -DNBODY_VISUALIZATION=1
CPPFLAGS += $(shell pkg-config --cflags glfw3 glew glm)
CPPFLAGS += -DGLFW_INCLUDE_NONE
LDLIBS += $(shell pkg-config --libs glfw3 glew)
LDLIBS += -framework OpenGL
else
CPPFLAGS += -DNBODY_VISUALIZATION=0
endif

OBJECTS := $(patsubst src/%.cpp,$(BUILD_DIR)/%.o,$(SOURCES))
DEPS := $(OBJECTS:.o=.d)

.PHONY: all clean

all: $(TARGET)

$(TARGET): $(OBJECTS) | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ $^ $(LDLIBS)

$(BUILD_DIR)/%.o: src/%.cpp Makefile | $(BUILD_DIR)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c $< -o $@

$(BUILD_DIR) $(BIN_DIR):
	mkdir -p $@

clean:
	$(RM) -r $(BUILD_DIR) $(TARGET)

-include $(DEPS)
