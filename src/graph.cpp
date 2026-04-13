#include "graph.h"
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <algorithm>
#include <iostream>
#include <numeric>

Graph loadDIMACS(const std::string& filepath) {
    std::ifstream f(filepath);
    if (!f.is_open())
        throw std::runtime_error("Cannot open: " + filepath);

    Graph g;
    std::string line;

    while (std::getline(f, line)) {
        if (line.empty() || line[0] == 'c') continue;

        std::istringstream ss(line);
        char type;
        ss >> type;

        if (type == 'p') {
            std::string fmt;
            ss >> fmt >> g.n >> g.m;
            g.adj.assign(g.n, std::vector<bool>(g.n, false));
            g.neighbors.resize(g.n);
            g.m = 0; // будем инкрементить сами в addEdge(u, v)
        } else if (type == 'e') {
            int u, v;
            ss >> u >> v;
            --u; --v; // DIMACS 1-indexed → 0-indexed
            g.addEdge(u, v);
        }
    }

    if (g.n == 0)
        throw std::runtime_error("Empty graph or wrong format");

    std::cout << "Loaded graph: n=" << g.n << " m=" << g.m << "\n";
    return g;
}

bool isClique(const Graph& g, const std::vector<int>& verts) {
    for (int i = 0; i < (int)verts.size(); ++i)
        for (int j = i + 1; j < (int)verts.size(); ++j)
            if (!g.hasEdge(verts[i], verts[j]))
                return false;
    return true;
}

std::vector<int> greedyClique(const Graph& g) {
    // Сортируем вершины по степени убывания
    std::vector<int> order(g.n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(),
              [&](int a, int b){ return g.neighbors[a].size() > g.neighbors[b].size(); });

    std::vector<int> clique;
    for (int v : order) {
        bool ok = true;
        for (int u : clique)
            if (!g.hasEdge(u, v)) { ok = false; break; }
        if (ok) clique.push_back(v);
    }
    return clique;
}

std::vector<std::vector<int>> generateIndependentSets(const Graph& g) {
    const int n = g.n;
    // covered[i][j] = true если пара уже покрыта каким-то НМ
    std::vector<std::vector<bool>> covered(n, std::vector<bool>(n, false));

    std::vector<std::vector<int>> sets;

    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (g.hasEdge(i, j))  continue; // ребро — не интересно
            if (covered[i][j])    continue; // уже покрыта

            // Жадно строим максимальное НМ, начиная с {i, j}
            std::vector<int> is = {i, j};

            for (int k = 0; k < n; ++k) {
                if (k == i || k == j) continue;
                bool canAdd = true;
                for (int v : is) {
                    if (g.hasEdge(k, v)) { canAdd = false; break; }
                }
                if (canAdd) is.push_back(k);
            }

            // Помечаем все пары внутри НМ как покрытые
            for (int a = 0; a < (int)is.size(); ++a)
                for (int b = a + 1; b < (int)is.size(); ++b)
                    covered[is[a]][is[b]] = covered[is[b]][is[a]] = true;

            sets.push_back(std::move(is));
        }
    }

    std::cout << "Generated " << sets.size() << " independent set constraints\n";
    return sets;
}