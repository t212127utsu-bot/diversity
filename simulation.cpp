#include "simulation.hpp"
#include "transmitter.hpp"
#include "channel.hpp"
#include "receiver.hpp"
#include "utils.hpp"
#include <iostream>
#include <complex>
#include <cmath>
#include <random>
#include <vector>

namespace {
    // Gray符号化: 整数 n を Grayコードに変換
    int index_to_gray(int n) {
        return n ^ (n >> 1);
    }

    // すべての送信候補インデックスの組み合わせ (M^K通り) を再帰的に生成
    void generate_all_index_combinations(int k, int K, int M, std::vector<int>& current, std::vector<std::vector<int>>& all_combinations) {
        if (k == K) {
            all_combinations.push_back(current);
            return;
        }
        for (int m = 0; m < M; ++m) {
            current[k] = m;
            generate_all_index_combinations(k + 1, K, M, current, all_combinations);
        }
    }
}

double run_simulation(double EbN0dB, int K, int n_bit, double theta, long long trials) {
    int M = (int)std::pow(2, n_bit);

    // 1. 回転行列Rの生成 (Eigenを排除して手動で作成)
    double rad = theta * M_PI / 180.0;
    std::vector<std::vector<double>> R(K, std::vector<double>(K, 0.0));
    
    if (K == 2) {
        double c = std::cos(rad);
        double s = std::sin(rad);
        R[0][0] = c; R[0][1] = -s;
        R[1][0] = s; R[1][1] = c;
    } else if (K == 3) {
        double c = std::cos(rad);
        double s = std::sin(rad);
        // R = Rz * Ry * Rx (theory_opt.cpp と同じ構成)
        double Rx[3][3] = {{1, 0, 0}, {0, c, -s}, {0, s, c}};
        double Ry[3][3] = {{c, 0, s}, {0, 1, 0}, {-s, 0, c}};
        double Rz[3][3] = {{c, -s, 0}, {s, c, 0}, {0, 0, 1}};
        
        double tmp[3][3] = {0};
        for(int i=0; i<3; i++) for(int j=0; j<3; j++) for(int k=0; k<3; k++) tmp[i][j] += Ry[i][k] * Rx[k][j];
        for(int i=0; i<3; i++) for(int j=0; j<3; j++) for(int k=0; k<3; k++) R[i][j] += Rz[i][k] * tmp[k][j];
    } else {
        // K=2, 3 以外は単位行列
        for(int i=0; i<K; i++) R[i][i] = 1.0;
    }

    // 2. 雑音分散の計算
    double EsN0_lin = std::pow(10.0, EbN0dB / 10.0) * (double)n_bit;
    double sigma_sq = (double)(M * M - 1) / (6.0 * EsN0_lin);
    double sigma = std::sqrt(sigma_sq);

    // 3. 全送信候補点 (y = Rx) の事前計算
    std::vector<std::vector<int>> all_combinations;
    std::vector<int> buf(K);
    generate_all_index_combinations(0, K, M, buf, all_combinations);

    std::vector<std::vector<double>> candidates_y(all_combinations.size(), std::vector<double>(K));
    for (size_t i = 0; i < all_combinations.size(); ++i) {
        std::vector<double> x_cand(K);
        for (int k = 0; k < K; ++k) {
            x_cand[k] = (double)(2 * all_combinations[i][k] + 1 - M);
        }
        // 行列乗算 y = Rx
        for (int row = 0; row < K; ++row) {
            candidates_y[i][row] = 0;
            for (int col = 0; col < K; ++col) {
                candidates_y[i][row] += R[row][col] * x_cand[col];
            }
        }
    }

    std::mt19937 gen(std::random_device{}());
    std::normal_distribution<double> n_dist(0.0, 1.0);

    long long error_bits = 0;

    for (long long t = 0; t < trials; t++) {
        // --- 送信側 ---
        std::vector<int> sent_indices(K);
        std::vector<double> x(K);
        std::uniform_int_distribution<int> dist(0, M - 1);
        for (int k = 0; k < K; ++k) {
            sent_indices[k] = dist(gen);
            x[k] = (double)(2 * sent_indices[k] + 1 - M);
        }

        std::vector<double> y(K);
        for (int row = 0; row < K; ++row) {
            y[row] = 0;
            for (int col = 0; col < K; ++col) {
                y[row] += R[row][col] * x[col];
            }
        }

        // --- 伝送路 (独立レイリーフェージング) ---
        std::vector<double> r(K);
        std::vector<double> h(K);
        for (int k = 0; k < K; ++k) {
            double h_real = n_dist(gen) / std::sqrt(2.0);
            double h_imag = n_dist(gen) / std::sqrt(2.0);
            h[k] = std::sqrt(h_real * h_real + h_imag * h_imag);
            r[k] = h[k] * y[k] + sigma * n_dist(gen);
        }

        // --- 受信側 (最尤判定: ML Detection) ---
        double min_metric = 1e18;
        int best_cand_idx = 0;

        for (int i = 0; i < (int)candidates_y.size(); ++i) {
            double metric = 0;
            for (int k = 0; k < K; ++k) {
                double diff = r[k] - h[k] * candidates_y[i][k];
                metric += diff * diff;
            }
            if (metric < min_metric) {
                min_metric = metric;
                best_cand_idx = i;
            }
        }

        // --- BER計算 ---
        const std::vector<int>& decoded_indices = all_combinations[best_cand_idx];
        for (int k = 0; k < K; ++k) {
            error_bits += Utils::hamming_distance(index_to_gray(sent_indices[k]), index_to_gray(decoded_indices[k]));
        }
    }

    return (double)error_bits / (trials * K * n_bit);
}
