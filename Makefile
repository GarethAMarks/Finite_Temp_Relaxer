CXX ?= g++
CXXFLAGS ?= -std=c++17 -O3 -fopenmp
CPPFLAGS ?=
LDLIBS ?= -lm -fopenmp

TARGET := finite_temp_relaxer
SOURCES := main.cpp solver.cpp mathutils.cpp seed_shooter.cpp
OBJECTS := $(SOURCES:.cpp=.o)
DEPFILES := $(OBJECTS:.o=.d)

.PHONY: all clean

all: $(TARGET)

$(TARGET): $(OBJECTS)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDLIBS)

%.o: %.cpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c $< -o $@

-include $(DEPFILES)

clean:
	rm -f $(OBJECTS) $(DEPFILES) $(TARGET)