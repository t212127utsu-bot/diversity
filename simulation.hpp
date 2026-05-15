#ifndef SIMULATION_HPP
#define SIMULATION_HPP

#include <vector>

// 既存の関数をSSD用に更新
// Eigenを排除し、標準的な型のみを使用
double run_simulation(double EbN0dB, int K, int n_bit, double theta, long long trials);

#endif
