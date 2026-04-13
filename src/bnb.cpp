#include "bnb.h"
#include "graph.h"

#include "Highs.h"

#include <cassert>
#include <cmath>
#include <iostream>
#include <chrono>
#include <algorithm>
#include <numeric>

using Clock = std::chrono::steady_clock;
using TP    = std::chrono::time_point<Clock>;

static constexpr double EPS = 1e-6;

inline bool isFractional(double v) {
    return v > EPS && v < 1.0 - EPS;
}

// Построение начальной LP-модели в HiGHS
// Возвращает индекс строки динамической нижней границы (sum x >= lb)
static int buildModel(
    Highs& highs,
    const Graph& g,
    const std::vector<std::vector<int>>& indepSets)
{
    const int n = g.n;

    HighsLp lp;
    lp.num_col_ = n;
    lp.sense_   = ObjSense::kMinimize;
    lp.offset_  = 0.0;

    lp.col_cost_.assign(n, -1.0);
    lp.col_lower_.assign(n, 0.0);
    lp.col_upper_.assign(n, 1.0);

    // Строки для независимых множеств: sum x_S <= 1
    const int numIS = (int)indepSets.size();

    // +1 строка для динамической нижней границы: sum x >= lb
    const int numRows = numIS + 1;
    const int lbRowIndex = numIS; // индекс последней строки

    lp.num_row_ = numRows;
    lp.row_lower_.resize(numRows);
    lp.row_upper_.resize(numRows);

    for (int r = 0; r < numIS; ++r) {
        lp.row_lower_[r] = -kHighsInf;
        lp.row_upper_[r] = 1.0;
    }
    // Динамическая граница — инициализируем lb=1 (хоть какую клику найдём)
    lp.row_lower_[lbRowIndex] = 1.0;
    lp.row_upper_[lbRowIndex] = kHighsInf;

    lp.a_matrix_.format_ = MatrixFormat::kRowwise;
    lp.a_matrix_.num_col_ = n;
    lp.a_matrix_.num_row_ = numRows;
    lp.a_matrix_.start_.resize(numRows + 1);

    HighsInt nnz = 0;
    for (int r = 0; r < numIS; ++r) {
        lp.a_matrix_.start_[r] = nnz;
        for (int v : indepSets[r]) {
            lp.a_matrix_.index_.push_back(v);
            lp.a_matrix_.value_.push_back(1.0);
            ++nnz;
        }
    }
    // Строка динамической границы: все переменные с коэффициентом 1
    lp.a_matrix_.start_[lbRowIndex] = nnz;
    for (int i = 0; i < n; ++i) {
        lp.a_matrix_.index_.push_back(i);
        lp.a_matrix_.value_.push_back(1.0);
        ++nnz;
    }
    lp.a_matrix_.start_[numRows] = nnz;

    HighsModel model;
    model.lp_ = std::move(lp);

    highs.setOptionValue("output_flag", false);
    highs.setOptionValue("presolve", "off"); // warm start требует выключить presolve
    highs.passModel(model);

    return lbRowIndex;
}

/* exploitMode=true  → ближе к 1 (быстро ищем улучшение клики)
// exploitMode=false → ближе к 0.5 (сбалансированное дерево, лучше отсечение)
static int chooseBranchVar(const std::vector<double>& x, bool exploitMode) {
    int    best     = -1;
    double bestScore = -1.0; // для exploit: max val; для prove: max (1 - dist)

    for (int i = 0; i < (int)x.size(); ++i) {
        if (!isFractional(x[i])) continue;
        double score = exploitMode
            ? x[i]                        // чем ближе к 1 — лучше
            : (1.0 - std::abs(x[i] - 0.5)); // чем ближе к 0.5 — лучше

        if (score > bestScore) {
            bestScore = score;
            best      = i;
        }
    }
    return best;
}*/

// Извлечение клики из (целого) LP-решения
static std::vector<int> extractClique(const std::vector<double>& x) {
    std::vector<int> clique;
    for (int i = 0; i < (int)x.size(); ++i)
        if (x[i] > 0.5) clique.push_back(i);
    return clique;
}

// BnB — состояние
struct BnBState {
    const Graph&  g;
    Highs&        highs;
    int           n;
    TP            t0;
    double        timeLimit;

    // Текущие границы переменных (изменяются при ветвлении, восстанавливаются)
    std::vector<double> colLo;
    std::vector<double> colHi;

    int              lbRowIndex = -1; // индекс строки sum(x) >= bestSize+1
    int              bestSize   = 0;
    std::vector<int> bestClique;

    long long nodesExplored = 0;
    long long lastImprovementNode = 0;   // узел, где последний раз вырос bestSize
    long long stableThreshold     = 30; // сколько узлов без улучшения → режим доказательства
    bool      timeLimitHit  = false;

    BnBState(const Graph& g_, Highs& h_, int n_, TP t0_, double tl,
             int lbRow, std::vector<int> initClique)
        : g(g_), highs(h_), n(n_), t0(t0_), timeLimit(tl),
          colLo(n_, 0.0), colHi(n_, 1.0),
          lbRowIndex(lbRow),
          bestSize((int)initClique.size()),
          bestClique(std::move(initClique))
    {}
};

// Верхняя оценка через жадную раскраску подграфа живых вершин.
// Число цветов >= размер клики, поэтому это корректная верхняя граница.
static int greedyColoringBound(const BnBState& st) {
    int forced = 0;
    std::vector<int> alive;
    alive.reserve(st.n);

    for (int i = 0; i < st.n; ++i) {
        if (st.colLo[i] > 0.5)      { ++forced; continue; } // зафиксирована в 1
        if (st.colHi[i] > 0.5)      alive.push_back(i);     // свободная
    }

    if (alive.empty()) return forced;

    std::vector<int> color(st.n, -1);
    int numColors = 0;

    sort(alive.begin(), alive.end(),
     [&](int a, int b) {
         return st.g.neighbors[a].size() > st.g.neighbors[b].size();
     });

    for (int v : alive) {
        // Собираем цвета, занятые соседями из alive
        std::vector<bool> used(numColors + 1, false);
        for (int u : st.g.neighbors[v])
            if (color[u] >= 0) used[color[u]] = true;

        int c = 0;
        while (c < (int)used.size() && used[c]) ++c;
        color[v] = c;
        if (c >= numColors) numColors = c + 1;
    }

    return forced + numColors;
}

static int chooseBranchVar(const BnBState& st,
                          const std::vector<double>& x,
                          bool exploitMode)
{
    int    best        = -1;
    int    bestAntiDegree  = -1;
    double bestScore   = -1.0;

    for (int i = 0; i < st.n; ++i) {
        if (!isFractional(x[i])) continue;
        if (st.colHi[i] < 0.5)   continue; // уже запрещена

        // anti vertex degree
        int antiDegree = 0;
        for (int j = 0; j < st.n; ++j) {
            if (j == i) continue;
            if (st.colHi[j] < 0.5) continue; // dead vertex

            // если НЕ сосед → при x[i]=1 её придётся убрать
            if (!st.g.hasEdge(i, j)) antiDegree++;
        }

        double score = exploitMode
            ? x[i]                                // ближе к 1
            : (1.0 - std::abs(x[i] - 0.5));       // ближе к 0.5

        if (antiDegree > bestAntiDegree ||
           (antiDegree == bestAntiDegree && score > bestScore))
        {
            bestAntiDegree = antiDegree;
            bestScore  = score;
            best       = i;
        }
    }

    return best;
}

// BnB
static void dfs(BnBState& st, HighsBasis parentBasis)
{
    using namespace std::chrono;

    if (duration<double>(Clock::now() - st.t0).count() >= st.timeLimit) {
        st.timeLimitHit = true;
        return;
    }

    // Верхняя оценка через раскраску
    {
        int colorBound = greedyColoringBound(st);
        if (colorBound <= st.bestSize) return;
    }

    ++st.nodesExplored;

    // Установить текущие границы переменных
    for (int i = 0; i < st.n; ++i)
        st.highs.changeColBounds(i, st.colLo[i], st.colHi[i]);

    // Warm start — передаём базис от родителя
    st.highs.setBasis(parentBasis);

    // Решить LP
    HighsStatus status = st.highs.run();
    if (status != HighsStatus::kOk) return;

    const HighsModelStatus ms = st.highs.getModelStatus();
    if (ms == HighsModelStatus::kInfeasible) return; // ветвь недопустима
    if (ms != HighsModelStatus::kOptimal)    return;

    // LP верхняя оценка
    double lpObj;
    st.highs.getInfoValue("objective_function_value", lpObj);
    lpObj = -lpObj; // мы минимизируем -sum, поэтому меняем знак

    // Обрезка по границе
    if (lpObj <= st.bestSize + 1.0 - EPS) return;

    // Запомним базис для дочерних узлов
    HighsBasis curBasis = st.highs.getBasis();

    const std::vector<double>& x = st.highs.getSolution().col_value;

    // Адаптивный выбор переменной для ветвления
    bool exploitMode = (st.nodesExplored - st.lastImprovementNode) < st.stableThreshold;
    int branchVar = chooseBranchVar(st, x, exploitMode);

    if (branchVar == -1) {
        // Все переменные целые — нашли потенциальную клику
        std::vector<int> cand = extractClique(x);
        if ((int)cand.size() > st.bestSize && isClique(st.g, cand)) {
            st.bestSize   = (int)cand.size();
            st.bestClique = cand;
            st.lastImprovementNode = st.nodesExplored;

            // обновляем динамическую нижнюю границу в LP
            // Теперь LP будет Infeasible во всех ветвях, где sum(x) < bestSize+1
            st.highs.changeRowBounds(st.lbRowIndex,
                (double)(st.bestSize + 1), kHighsInf);

            double elapsed = duration<double>(Clock::now() - st.t0).count();
            std::cout << "  [BnB : " << elapsed << "s] new best = "
                      << st.bestSize << "  (nodes=" << st.nodesExplored << ")\n";
        }
        return;
    }

    // Ветвь x[branchVar] = 1
    // Сначала ветвь =1: быстрее находим хорошую клику и обновляем bestSize
    {
        double savedLo = st.colLo[branchVar];
        st.colLo[branchVar] = 1.0;

        // 3: propagation
        // Если x[v]=1, то все вершины НЕ смежные с v должны быть 0
        // Явно фиксируем их в 0 — LP решается быстрее на меньшем числе переменных.
        std::vector<int> fixed0;
        for (int i = 0; i < st.n; ++i) {
            if (i == branchVar) continue;
            if (st.colHi[i] < 0.5) continue;        // уже 0
            if (!st.g.hasEdge(branchVar, i)) {
                st.colHi[i] = 0.0;
                fixed0.push_back(i);
            }
        }

        dfs(st, curBasis);

        // Откат
        st.colLo[branchVar] = savedLo;
        for (int i : fixed0) st.colHi[i] = 1.0;
    }

    // ── Ветвь x[branchVar] = 0 ──────────────────────────────────────────────
    {
        double savedHi = st.colHi[branchVar];
        st.colHi[branchVar] = 0.0;
        dfs(st, curBasis);
        st.colHi[branchVar] = savedHi;
    }
}

// Публичная точка входа
BnBResult solveMaxClique(const Graph& g, double time_limit_sec)
{
    const int n = g.n;

    // 1. Независимые множества → сильные неравенства
    auto indepSets = generateIndependentSets(g);

    // 2. Построить HiGHS-модель; получаем индекс строки динамической границы
    Highs highs;
    int lbRowIndex = buildModel(highs, g, indepSets);

    // 3. Жадная начальная клика (инициализация нижней границы)
    std::vector<int> initClique = greedyClique(g);
    std::cout << "Greedy initial clique size: " << initClique.size() << "\n";
    assert(isClique(g, initClique));

    // 4. Сразу ставим динамическую границу по размеру жадной клики
    highs.changeRowBounds(lbRowIndex,
        (double)(initClique.size() + 1), kHighsInf);

    // 5. Решить корневое LP
    highs.run();
    const HighsModelStatus rootMs = highs.getModelStatus();
    if (rootMs == HighsModelStatus::kInfeasible) {
        // Жадная клика уже оптимальна (LP сразу Infeasible, значит граница >= LP)
        std::cout << "Root LP infeasible — greedy clique is optimal!\n";
        BnBResult res;
        res.clique       = initClique;
        res.size         = (int)initClique.size();
        res.proven_opt   = true;
        res.nodes_explored = 0;
        return res;
    }
    assert(rootMs == HighsModelStatus::kOptimal);

    double rootBound;
    highs.getInfoValue("objective_function_value", rootBound);
    rootBound = -rootBound;
    std::cout << "Root LP bound: " << rootBound << "\n";

    // 6. BnB
    BnBState st(g, highs, n, Clock::now(), time_limit_sec,
                lbRowIndex, initClique);

    HighsBasis rootBasis = highs.getBasis();
    dfs(st, rootBasis);

    BnBResult res;
    res.clique         = st.bestClique;
    res.size           = st.bestSize;
    res.proven_opt     = !st.timeLimitHit;
    res.nodes_explored = st.nodesExplored;
    return res;
}