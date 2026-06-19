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

    // 回転行列 R の生成 (資料の定義に基づく)
    void get_rotation_matrix_under(int K, double theta_deg_under, std::vector<std::vector<double>>& R_under) {
        double rad_under = theta_deg_under * M_PI / 180.0;
        double c = std::cos(rad_under);
        double s = std::sin(rad_under);

        if (K == 2) {
            R_under[0][0] = c; R_under[0][1] = -s;
            R_under[1][0] = s; R_under[1][1] = c;
        } else if (K == 3) {
            double c2 = c * c;
            double s2 = s * s;
            double s3 = s2 * s;
            // 正しい回転行列の要素定義 (R = Rz * Ry * Rx)
            R_under[0][0] = c2;             R_under[0][1] = c * s2 - s * c; R_under[0][2] = c2 * s + s2;
            R_under[1][0] = s * c;          R_under[1][1] = s3 + c2;        R_under[1][2] = s2 * c - c * s;
            R_under[2][0] = -s;             R_under[2][1] = c * s;          R_under[2][2] = c2;
        } else {
            // デフォルトは単位行列
            for(int i=0; i<K; ++i) R_under[i][i] = 1.0;
        }
    }
}

double run_simulation(double EbN0dB, int K, int n_bit, double theta, long long trials) {
    int M = (int)std::pow(2, n_bit);

    // 1. 回転行列 R の生成と転置 Rt の用意
    std::vector<std::vector<double>> R(K, std::vector<double>(K, 0.0));
    get_rotation_matrix_under(K, theta, R);

    std::vector<std::vector<double>> Rt(K, std::vector<double>(K));
    for (int i = 0; i < K; ++i) {
        for (int j = 0; j < K; ++j) {
            Rt[i][j] = R[j][i];
        }
    }

    // 2. 雑音分散の計算
    // Es/N0 = Eb/N0 * (bits_per_complex_symbol), 1シンボルは I,Q 各 n_bit なので計 2*n_bit
    double EbN0_lin = std::pow(10.0, EbN0dB / 10.0);
    double EsN0_lin = EbN0_lin * (2.0 * n_bit);
    // 信号点 {±1, ±3, ...} の平均電力 E_avg = (M^2-1)/3
    // Complex Es = 2 * E_avg. sigma^2 = Es / (2 * EsN0_lin) = (M^2-1) / (3 * EsN0_lin)
    double sigma_sq = (double)(M * M - 1) / (3.0 * EsN0_lin);
    double sigma = std::sqrt(sigma_sq);

    // 3. 送信候補点 (y_hat = Rt * x_hat) の事前計算 (I, Q 共通)
    std::vector<std::vector<int>> all_combinations;
    std::vector<int> buf(K);
    generate_all_index_combinations(0, K, M, buf, all_combinations);

    std::vector<std::vector<double>> candidates_y(all_combinations.size(), std::vector<double>(K));
    for (size_t i = 0; i < all_combinations.size(); ++i) {
        for (int row = 0; row < K; ++row) {
            candidates_y[i][row] = 0;
            for (int col = 0; col < K; ++col) {
                double x_val = (double)(2 * all_combinations[i][col] + 1 - M);
                candidates_y[i][row] += Rt[row][col] * x_val;
            }
        }
    }

    std::mt19937 gen(std::random_device{}());
    std::normal_distribution<double> n_dist(0.0, 1.0);

    long long error_bits = 0;

    for (long long t = 0; t < trials; t++) {
        // --- 送信側: I軸とQ軸の独立生成 ---
        std::vector<int> sent_idx_I(K), sent_idx_Q(K);
        std::vector<double> y_I(K, 0.0), y_Q(K, 0.0);
        std::uniform_int_distribution<int> dist(0, M - 1);

        for (int k = 0; k < K; ++k) {
            sent_idx_I[k] = dist(gen);
            sent_idx_Q[k] = dist(gen);
        }

        // 行列演算 y = Rt * x (IとQを独立に回転)
        for (int i = 0; i < K; ++i) {
            for (int j = 0; j < K; ++j) {
                y_I[i] += Rt[i][j] * (double)(2 * sent_idx_I[j] + 1 - M);
                y_Q[i] += Rt[i][j] * (double)(2 * sent_idx_Q[j] + 1 - M);
            }
        }

        // --- 伝送路: 独立レイリーフェージング ---
        // I成分とQ成分が異なるフェージング(h_I, h_Q)を通ることでダイバーシチを確保
        std::vector<double> r_I(K), r_Q(K), h_I(K), h_Q(K);
        auto gen_rayleigh = [&]() {
            double real = n_dist(gen) / std::sqrt(2.0);
            double imag = n_dist(gen) / std::sqrt(2.0);
            return std::sqrt(real * real + imag * imag);
        };

        for (int k = 0; k < K; ++k) {
            h_I[k] = gen_rayleigh();
            h_Q[k] = gen_rayleigh();
            r_I[k] = h_I[k] * y_I[k] + sigma * n_dist(gen);
            r_Q[k] = h_Q[k] * y_Q[k] + sigma * n_dist(gen);
        }

        // --- 受信側: 最尤判定 (ML Detection) ---
        auto ml_detect = [&](const std::vector<double>& r, const std::vector<double>& h) {
            double min_metric = 1e18;
            int best_idx = 0;
            for (int i = 0; i < (int)candidates_y.size(); ++i) {
                double metric = 0;
                for (int k = 0; k < K; ++k) {
                    double diff = r[k] - h[k] * candidates_y[i][k];
                    metric += diff * diff;
                }
                if (metric < min_metric) {
                    min_metric = metric;
                    best_idx = i;
                }
            }
            return best_idx;
        };

        int decoded_idx_I = ml_detect(r_I, h_I);
        int decoded_idx_Q = ml_detect(r_Q, h_Q);

        // --- 誤りビット数のカウント ---
        for (int k = 0; k < K; ++k) {
            error_bits += Utils::hamming_distance(index_to_gray(sent_idx_I[k]), index_to_gray(all_combinations[decoded_idx_I][k]));
            error_bits += Utils::hamming_distance(index_to_gray(sent_idx_Q[k]), index_to_gray(all_combinations[decoded_idx_Q][k]));
        }
    }

    return (double)error_bits / (trials * K * 2 * n_bit);
}
