CXX = g++
CXXFLAGS = -std=c++17 -Wall -Wextra -O2
TARGET = berlekamp

SRCS = $(wildcard *.cpp)
OBJS = $(SRCS:.cpp=.o)

all: $(TARGET) clean_objs

$(TARGET): $(OBJS)
	$(CXX) $(CXXFLAGS) -o $@ $^

%.o: %.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

clean_objs:
	rm -f $(OBJS)

clean:
	rm -f $(OBJS) $(TARGET)

.PHONY: all clean clean_objs
