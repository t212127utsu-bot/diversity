#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <algorithm>

using namespace std;

// Gray符号変換
int gray_code(int n) {
    return n ^ (n >> 1);
}

// ハミング距離
int hamming_dist(int a, int b) {
    int val = a ^ b;
    int dist = 0;
    while (val > 0) {
        if (val & 1) dist++;
        val >>= 1;
    }
    return dist;
}

// 全送信ベクトルの生成 (M^K通り)
void generate_vectors(int k, int K, const vector<int>& symbols, vector<int>& current, vector<vector<int>>& all_x) {
    if (k == K) {
        all_x.push_back(current);
        return;
    }
    for (int s : symbols) {
        current[k] = s;
        generate_vectors(k + 1, K, symbols, current, all_x);
    }
}

// 一般化評価関数 f(theta)
// K次元、M変調、theta(度)
double calc_f_generalized(double theta_deg, int K, int M) {
    int n_bit = (int)(log2(M) + 0.5);
    double rad = theta_deg * M_PI / 180.0;
    
    // 回転行列 R の生成 (K=2限定)
    // ※後でK=3へ拡張するが、まずはK=2の検証用
    double R[2][2];
    if (K == 2) {
        R[0][0] = cos(rad); R[0][1] = -sin(rad);
        R[1][0] = sin(rad); R[1][1] = cos(rad);
    }

    vector<int> symbols;
    for (int i = 0; i < M; ++i) symbols.push_back(2 * i + 1 - M);

    vector<vector<int>> all_x;
    vector<int> buf(K);
    generate_vectors(0, K, symbols, buf, all_x);

    double total_f = 0;
    for (size_t i = 0; i < all_x.size(); ++i) {
        for (size_t j = 0; j < all_x.size(); ++j) {
            if (i == j) continue;

            // 距離ベクトル dx = x - x_hat
            double dx[2], dy[2];
            for(int k=0; k<K; ++k) dx[k] = (double)all_x[i][k] - all_x[j][k];

            // dy = R * dx
            dy[0] = R[0][0] * dx[0] + R[0][1] * dx[1];
            dy[1] = R[1][0] * dx[0] + R[1][1] * dx[1];

            // 積距離の計算
            double prod_dist = (dy[0] * dy[0]) * (dy[1] * dy[1]);
            if (prod_dist < 1e-12) return 1e18; // 特異点回避

            // ハミング距離の計算
            int h_dist = 0;
            for (int k = 0; k < K; ++k) {
                int idx_i = (all_x[i][k] + M - 1) / 2;
                int idx_j = (all_x[j][k] + M - 1) / 2;
                h_dist += hamming_dist(gray_code(idx_i), gray_code(idx_j));
            }

            total_f += (double)h_dist / prod_dist;
        }
    }
    // 式通りの正規化: 1 / (M^K * log2 M)
    return total_f / (pow(M, K) * n_bit);
}

int main() {
    int K = 2;
    int M = 2;
    cout << fixed << setprecision(6);
    cout << "--- Baseline Validation: K=" << K << ", M=" << M << " ---" << endl;

    double min_f = 1e18;
    double opt_theta = 0;

    // 1次探索 (0.1度刻み)
    for (double th = 0.1; th <= 45.0; th += 0.1) {
        double f = calc_f_generalized(th, K, M);
        if (f < min_f) {
            min_f = f;
            opt_theta = th;
        }
    }

    // 2次探索 (極値付近を0.001度刻みで精査)
    double start = max(0.1, opt_theta - 0.5);
    double end = min(45.0, opt_theta + 0.5);
    for (double th = start; th <= end; th += 0.001) {
        double f = calc_f_generalized(th, K, M);
        if (f < min_f) {
            min_f = f;
            opt_theta = th;
        }
    }

    cout << "Optimal Theta  : " << opt_theta << " deg" << endl;
    cout << "Minimum f(theta): " << min_f << endl;
    
    // 理論値 27.37° との比較
    if (abs(opt_theta - 27.37) < 0.05) {
        cout << "Result: VALIDATED (Matches theoretical value 27.37 deg)" << endl;
    } else {
        cout << "Result: DISCREPANCY DETECTED" << endl;
    }

    return 0;
}
