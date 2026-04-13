#include <iostream>
#include <string>
#include <chrono>
#include "graph.h"
#include "bnb.h"

std::string projectRoot = PROJECT_ROOT;

int main(int argc, char** argv)
{
    std::string filepath = projectRoot + "/data/C125.9.clq";
    if (argc > 1) filepath = projectRoot + "/data/" + argv[1];

    double timeLimit = 180.0;
    if (argc > 2) timeLimit = std::stod(argv[2]);

    std::cout << "=== Max Clique BnB ===\n";
    std::cout << "File: " << filepath << "\n";
    std::cout << "Time limit: " << timeLimit << "s\n\n";

    Graph g = loadDIMACS(filepath);

    auto t0 = std::chrono::steady_clock::now();
    BnBResult result = solveMaxClique(g, timeLimit);
    double elapsed = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - t0).count();

    // ── Вывод результата ──
    std::cout << "\n=== RESULT ===\n";
    std::cout << "Clique size  : " << result.size << "\n";
    std::cout << "Proven opt.  : " << (result.proven_opt ? "YES" : "NO (timeout)") << "\n";
    std::cout << "Nodes expored: " << result.nodes_explored << "\n";
    std::cout << "Time elapsed : " << elapsed << "s\n";

    // ── Чекер ──
    std::cout << "\nVertices     : ";
    for (int v : result.clique) std::cout << v + 1 << " "; // 1-indexed для вывода
    std::cout << "\n";

    if (!isClique(g, result.clique)) {
        std::cerr << "ERROR: Not a valid clique!\n";
        return 1;
    }
    std::cout << "Checker      : OK (valid clique)\n";
    return 0;
}