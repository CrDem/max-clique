#pragma once
#include "graph.h"
#include <vector>
#include <chrono>

struct BnBResult {
    std::vector<int> clique;   // вершины оптимальной клики (0-indexed)
    int  size       = 0;
    bool proven_opt = false;   // доказана ли оптимальность
    long long nodes_explored = 0;
};

BnBResult solveMaxClique(
    const Graph& g,
    double time_limit_sec = 300.0
);