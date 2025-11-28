CXX = g++
CXXFLAGS = -O3 --std=c++23
TARGET = build/chempute
SOURCE = chempute.cpp

all: $(TARGET)

$(TARGET): $(SOURCE)
	@mkdir -p build
	$(CXX) $(CXXFLAGS) -o $(TARGET) $(SOURCE)

clean:
	rm -rf build
