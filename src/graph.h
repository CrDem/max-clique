#pragma once
#include <vector>
#include <string>

struct Graph {
    int n = 0;
    int m = 0;
    std::vector<std::vector<bool>> adj;        // матрица смежности O(n^2)
    std::vector<std::vector<int>>  neighbors;  // списки смежности

    bool hasEdge(int u, int v) const { return adj[u][v]; }

    void addEdge(int u, int v) {
        if (u == v || adj[u][v]) return;
        adj[u][v] = adj[v][u] = true;
        neighbors[u].push_back(v);
        neighbors[v].push_back(u);
        ++m;
    }
};

// Загрузка из формата DIMACS .clq
Graph loadDIMACS(const std::string& filepath);

// Проверка, является ли множество вершин кликой
bool isClique(const Graph& g, const std::vector<int>& verts);

// Жадная начальная клика (для инициализации нижней границы)
std::vector<int> greedyClique(const Graph& g);

// Генерация независимых множеств для сильных неравенств
// Покрываем каждую пару (i,j) без ребра хотя бы одним НМ
std::vector<std::vector<int>> generateIndependentSets(const Graph& g);