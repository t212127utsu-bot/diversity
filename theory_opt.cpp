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

// K=2, M-PAM の評価関数 f(theta)
double calc_f_2d(double theta_deg, int M) {
    int K = 2;
    int n_bit = (int)log2(M);
    double rad = theta_deg * M_PI / 180.0;
    
    // 回転行列 R
    double R[2][2] = {
        {cos(rad), -sin(rad)},
        {sin(rad),  cos(rad)}
    };

    vector<int> symbols;
    for (int i = 0; i < M; ++i) symbols.push_back(2 * i + 1 - M);

    vector<vector<int>> all_x;
    for (int i = 0; i < M; ++i) {
        for (int j = 0; j < M; ++j) {
            all_x.push_back({symbols[i], symbols[j]});
        }
    }

    double total_f = 0;
    for (int i = 0; i < all_x.size(); ++i) {
        for (int j = 0; j < all_x.size(); ++j) {
            if (i == j) continue;

            double dx[2] = {(double)all_x[i][0] - all_x[j][0], (double)all_x[i][1] - all_x[j][1]};
            double dy[2] = {
                R[0][0] * dx[0] + R[0][1] * dx[1],
                R[1][0] * dx[0] + R[1][1] * dx[1]
            };

            double prod_dist = (dy[0] * dy[0]) * (dy[1] * dy[1]);

            if (prod_dist < 1e-9) return 1e18;

            int h_dist = 0;
            for (int k = 0; k < K; ++k) {
                int idx_i = (all_x[i][k] + M - 1) / 2;
                int idx_j = (all_x[j][k] + M - 1) / 2;
                h_dist += hamming_dist(gray_code(idx_i), gray_code(idx_j));
            }
            total_f += (double)h_dist / prod_dist;
        }
    }
    return total_f / (pow(M, K) * n_bit);
}

// K=3, M=2 (BPSK) の評価関数 f(theta)
double calc_f_3d(double theta_deg, int M) {
    int K = 3;
    int n_bit = (int)log2(M);
    double rad = theta_deg * M_PI / 180.0;
    
    double c = cos(rad);
    double s = sin(rad);

    // R = Rz * Ry * Rx
    // Rx = [1 0 0; 0 c -s; 0 s c]
    // Ry = [c 0 s; 0 1 0; -s 0 c]
    // Rz = [c -s 0; s c 0; 0 0 1]
    
    // R = [c*c, c*s*s - s*c, c*s*c + s*s;
    //      s*c, s*s*s + c*c, s*s*c - c*s;
    //      -s,  c*s,         c*c]
    // 手計算ミスを防ぐため、行列乗算を逐次行う
    double Rx[3][3] = {{1, 0, 0}, {0, c, -s}, {0, s, c}};
    double Ry[3][3] = {{c, 0, s}, {0, 1, 0}, {-s, 0, c}};
    double Rz[3][3] = {{c, -s, 0}, {s, c, 0}, {0, 0, 1}};
    
    double tmp[3][3] = {0};
    for(int i=0; i<3; i++) for(int j=0; j<3; j++) for(int k=0; k<3; k++) tmp[i][j] += Ry[i][k] * Rx[k][j];
    
    double R[3][3] = {0};
    for(int i=0; i<3; i++) for(int j=0; j<3; j++) for(int k=0; k<3; k++) R[i][j] += Rz[i][k] * tmp[k][j];

    vector<int> symbols;
    for (int i = 0; i < M; ++i) symbols.push_back(2 * i + 1 - M);

    vector<vector<int>> all_x;
    for (int i = 0; i < M; ++i) {
        for (int j = 0; j < M; ++j) {
            for (int l = 0; l < M; ++l) {
                all_x.push_back({symbols[i], symbols[j], symbols[l]});
            }
        }
    }

    double total_f = 0;
    for (int i = 0; i < all_x.size(); ++i) {
        for (int j = 0; j < all_x.size(); ++j) {
            if (i == j) continue;

            double dx[3] = {(double)all_x[i][0] - all_x[j][0], (double)all_x[i][1] - all_x[j][1], (double)all_x[i][2] - all_x[j][2]};
            double dy[3] = {0, 0, 0};
            for(int row=0; row<3; row++) for(int col=0; col<3; col++) dy[row] += R[row][col] * dx[col];

            double prod_dist = (dy[0] * dy[0]) * (dy[1] * dy[1]) * (dy[2] * dy[2]);

            if (prod_dist < 1e-9) return 1e18;

            int h_dist = 0;
            for (int k = 0; k < K; ++k) {
                int idx_i = (all_x[i][k] + M - 1) / 2;
                int idx_j = (all_x[j][k] + M - 1) / 2;
                h_dist += hamming_dist(gray_code(idx_i), gray_code(idx_j));
            }
            total_f += (double)h_dist / prod_dist;
        }
    }
    return total_f / (pow(M, K) * n_bit);
}

int main() {
    cout << fixed << setprecision(4);
    
    cout << "--- Task 1: K=2, M=4 (4-PAM) Optimization ---" << endl;
    double min_f2 = 1e18;
    double opt_theta2 = 0;
    for (double th = 0.1; th < 45.0; th += 0.1) {
        double f = calc_f_2d(th, 4);
        if (f < min_f2) {
            min_f2 = f;
            opt_theta2 = th;
        }
    }
    cout << "Optimal Theta: " << opt_theta2 << " deg" << endl;
    cout << "Minimum f(theta): " << min_f2 << endl;

    cout << "\n--- Task 2: K=3, M=2 (BPSK) Optimization ---" << endl;
    double min_f3 = 1e18;
    double opt_theta3 = 0;
    for (double th = 0.1; th < 90.0; th += 0.1) {
        double f = calc_f_3d(th, 2);
        if (f < min_f3) {
            min_f3 = f;
            opt_theta3 = th;
        }
    }
    cout << "Optimal Theta: " << opt_theta3 << " deg" << endl;
    cout << "Minimum f(theta): " << min_f3 << endl;

    return 0;
}
