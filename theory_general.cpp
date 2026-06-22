#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <algorithm>
#include <fstream>

using namespace std;

// 命名規則: _under を使用


// Gray符号変換
int gray_code_under(int n) {
    return n ^ (n >> 1);
}

// 二項係数 nCr
long long nCr_under(int n, int r) {
    if (r < 0 || r > n) return 0;
    if (r == 0 || r == n) return 1;
    if (r > n / 2) r = n - r;
    long long res = 1;
    for (int i = 1; i <= r; ++i) {
        res = res * (n - i + 1) / i;
    }
    return res;
}

// ハミング距離
int hamming_dist_under(int a, int b) {
    int val = a ^ b;
    int dist = 0;
    while (val > 0) {
        if (val & 1) dist++;
        val >>= 1;
    }
    return dist;
}

// 全送信シンボルベクトルの生成
void generate_vectors_under(int k, int K, int M, const vector<int>& symbols, vector<int>& current, vector<vector<int>>& all_m_under) {
    if (k == K) {
        all_m_under.push_back(current);
        return;
    }
    for (int i = 0; i < M; ++i) {
        current[k] = symbols[i];
        generate_vectors_under(k + 1, K, M, symbols, current, all_m_under);
    }
}

// 回転行列 R の生成 (資料の定義に基づく)
void get_rotation_matrix_under(int K, double theta_deg_under, vector<vector<double>>& R_under) {
    double rad_under = theta_deg_under * M_PI / 180.0;
    double c = cos(rad_under);
    double s = sin(rad_under);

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

// 組み合わせ nCr (PER計算用)
double nCr_double(int n, int r) {
    if (r < 0 || r > n) return 0.0;
    if (r == 0 || r == n) return 1.0;
    if (r > n / 2) r = n - r;
    double res = 1.0;
    for (int i = 1; i <= r; ++i) {
        res = res * (double)(n - i + 1) / (double)i;
    }
    return res;
}

double calculate_general_theory_ber_under(int K_under, int n_bit_under, double theta_deg_under, double EbN0_dB_under) {
    int M_under = pow(2, n_bit_under);
    double EbN0_lin_under = pow(10.0, EbN0_dB_under / 10.0);
    
    // 平均SNR期待値の計算のための係数: 6 * log2(M) / (M^2 - 1) * Eb/N0 (document.pdf 式 8, 28)
    double gamma_factor = (6.0 * (double)n_bit_under) / (M_under * M_under - 1.0) * EbN0_lin_under;

    // 信号点生成 (ここでは座標ではなく、後でインデックス計算に使うための準備)
    vector<int> symbols;
    for (int i = 0; i < M_under; ++i) symbols.push_back(2 * i + 1 - M_under);

    vector<vector<int>> all_m_under;
    vector<int> buf(K_under);
    generate_vectors_under(0, K_under, M_under, symbols, buf, all_m_under);

    // 回転行列
    vector<vector<double>> R_under(K_under, vector<double>(K_under, 0.0));
    get_rotation_matrix_under(K_under, theta_deg_under, R_under);

    double total_ber_sum = 0.0;
    int num_vectors = all_m_under.size();

    // 台形法による Craig の数値積分用パラメータ (N = 50 分割)
    int num_steps = 100;
    double dtheta = (M_PI / 2.0) / num_steps;

    // 二重ループ: i = 0 to M^K-1, hat_i = i+1 to M^K-1
    for (int i = 0; i < num_vectors; ++i) {
        for (int hat_i = i + 1; hat_i < num_vectors; ++hat_i) {
            
            // ハミング距離 kappa (正規化済み: document2 Eq.36)
            int kappa_raw = 0;
            for (int k = 0; k < K_under; ++k) {
                int idx_i = (all_m_under[i][k] + M_under - 1) / 2;
                int idx_hat = (all_m_under[hat_i][k] + M_under - 1) / 2;
                kappa_raw += hamming_dist_under(gray_code_under(idx_i), gray_code_under(idx_hat));
            }
            double kappa = (double)kappa_raw / (double)(K_under * n_bit_under);

            // 各次元の dy_k^2 を計算
            vector<double> dy2_under(K_under, 0.0);
            for (int row = 0; row < K_under; ++row) {
                double dy_k = 0;
                for (int col = 0; col < K_under; ++col) {
                    int m_i = (all_m_under[i][col] + M_under - 1) / 2;
                    int m_hat = (all_m_under[hat_i][col] + M_under - 1) / 2;
                    dy_k += R_under[col][row] * (double)(m_hat - m_i);
                }
                dy2_under[row] = dy_k * dy_k;
            }

            // Craig の公式に基づく積分の計算 (trapezoidal rule)
            double per_sum = 0.0;
            for (int s_idx = 1; s_idx < num_steps; ++s_idx) {
                double t_val = s_idx * dtheta;
                double sin2 = sin(t_val) * sin(t_val);
                double prod_term = 1.0;
                for (int k = 0; k < K_under; ++k) {
                    prod_term *= 1.0 / (1.0 + (gamma_factor * dy2_under[k]) / (2.0 * sin2));
                }
                per_sum += prod_term;
            }
            
            // theta = pi/2 (sin^2 = 1) の寄与
            double prod_half_pi = 1.0;
            for (int k = 0; k < K_under; ++k) {
                prod_half_pi *= 1.0 / (1.0 + (gamma_factor * dy2_under[k]) / 2.0);
            }
            
            // theta = 0 の寄与は sin^2(0) = 0 より分母が無限大になるため、値は 0 になります (0.5 * 0 = 0)
            double per_val = (dtheta / M_PI) * (per_sum + 0.5 * prod_half_pi);

            // 左右対称なペアなので 2倍して足し合わせる
            total_ber_sum += 2.0 * kappa * per_val;
        }
    }

    // 全体の送信シンボル数 M^K で割り、BERを返却
    return total_ber_sum / (double)num_vectors;
}

int main(int argc, char* argv[]) {
    if (argc < 4) {
        cout << "Usage: ./theory_general <K> <n_bit> <EbN0_dB>" << endl;
        return 1;
    }

    int K_under = stoi(argv[1]);
    int n_bit_under = stoi(argv[2]);
    double EbN0_dB_under = stod(argv[3]);
    double start_th = 0.0;
    double end_th = (K_under == 3) ? 90.0 : 45.0;
    double step_th = 0.01;

    if (argc >= 5) {
        start_th = stod(argv[4]);
    }
    if (argc >= 6) {
        end_th = stod(argv[5]);
    }
    if (argc >= 7) {
        step_th = stod(argv[6]);
    }

    cout << fixed << setprecision(6);
    cout << "--- Generalized SSD Theory Analysis ---" << endl;
    cout << "K: " << K_under << ", M: " << pow(2, n_bit_under) << ", Eb/N0: " << EbN0_dB_under << " dB" << endl;
    cout << "---------------------------------------" << endl;
    cout << " theta [deg] |      BER_theory" << endl;
    cout << "-------------|-------------------------" << endl;

    string out_dir = "C:/Users/Ide Nanako/Desktop/result/";
    string filename = out_dir + "theory_general_eq43_K" + to_string(K_under) + "_M" + to_string((int)pow(2, n_bit_under)) + "_EbN0" + to_string((int)EbN0_dB_under) + ".csv";
    ofstream ofs(filename);
    ofs << "theta,BER_theory" << endl;

    double min_ber_under = 1e30;
    double best_theta_under = -1.0;

    for (double th = start_th; th <= end_th + 0.0001; th += step_th) {
        double ber = calculate_general_theory_ber_under(K_under, n_bit_under, th, EbN0_dB_under);
        cout << setw(12) << th << " | " << scientific << setprecision(8) << ber << endl;
        ofs << fixed << setprecision(4) << th << "," << scientific << ber << endl;

        if (ber < min_ber_under) {
            min_ber_under = ber;
            best_theta_under = th;
        }
    }

    // 最適角のピンポイント計算用 (もし範囲に含まれなければ)
    double opt_target = 24.095;
    if (K_under == 3 && start_th <= opt_target && opt_target <= end_th) {
        double ber = calculate_general_theory_ber_under(K_under, n_bit_under, opt_target, EbN0_dB_under);
        cout << "[Ref] " << setw(6) << opt_target << " | " << scientific << ber << endl;
        if (ber < min_ber_under) {
            min_ber_under = ber;
            best_theta_under = opt_target;
        }
    }

    cout << "---------------------------------------" << endl;
    cout << ">>> Optimal Angle: " << fixed << setprecision(4) << best_theta_under << " deg" << endl;
    cout << ">>> Minimum BER  : " << scientific << setprecision(8) << min_ber_under << endl;
    cout << "---------------------------------------" << endl;

    ofs.close();
    return 0;
}
