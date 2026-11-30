CXX      = g++
CXXFLAGS = -std=c++17 -O2 -Wall
SRC      = inflaton.cc
EXE      = inflaton

all: $(EXE)

$(EXE): $(SRC)
	$(CXX) $(CXXFLAGS) $(SRC) -o $(EXE)

run: $(EXE)
	./$(EXE)

plot: run
	python3 show.py

clean:
	rm -f $(EXE) phi*.dat time.dat