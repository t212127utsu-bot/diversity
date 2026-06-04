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
        // 資料の式 51-61
        R_under[0][0] = c2;             R_under[0][1] = -s * c;         R_under[0][2] = -s;
        R_under[1][0] = s * c + s2 * c; R_under[1][1] = c2 - s3;        R_under[1][2] = -s * c;
        R_under[2][0] = s2 - s * c2;    R_under[2][1] = s * c + s2 * c; R_under[2][2] = c2;
    } else {
        // デフォルトは単位行列
        for(int i=0; i<K; ++i) R_under[i][i] = 1.0;
    }
}

double calculate_general_theory_ber_under(int K_under, int n_bit_under, double theta_deg_under, double EbN0_dB_under) {
    int M_under = pow(2, n_bit_under);
    double EbN0_lin_under = pow(10.0, EbN0_dB_under / 10.0);
    
    // 1. 係数の修正: nCr(2K, K) を追加
    double new_coefficient = (double)nCr_under(2 * K_under, K_under) * 
                             pow((M_under * M_under - 1.0) / (12.0 * M_under * (double)n_bit_under * EbN0_lin_under), K_under);

    // 信号点生成
    vector<int> symbols;
    for (int i = 0; i < M_under; ++i) symbols.push_back(2 * i + 1 - M_under);

    vector<vector<int>> all_m_under;
    vector<int> buf(K_under);
    generate_vectors_under(0, K_under, M_under, symbols, buf, all_m_under);

    // 回転行列
    vector<vector<double>> R_under(K_under, vector<double>(K_under, 0.0));
    get_rotation_matrix_under(K_under, theta_deg_under, R_under);

    double double_sum_under = 0;

    // 二重ループ: i = 0 to M^K-1, hat_i = i+1 to M^K-1
    for (int i = 0; i < all_m_under.size(); ++i) {
        for (int hat_i = i + 1; hat_i < all_m_under.size(); ++hat_i) {
            
            // ハミング距離 kappa
            int kappa_under = 0;
            for (int k = 0; k < K_under; ++k) {
                int idx_i = (all_m_under[i][k] + M_under - 1) / 2;
                int idx_hat = (all_m_under[hat_i][k] + M_under - 1) / 2;
                kappa_under += hamming_dist_under(gray_code_under(idx_i), gray_code_under(idx_hat));
            }

            // 2. 積距離項の計算: インデックス差に正規化するため 2.0 で割る
            double prod_inv_dy2_under = 1.0;
            for (int row = 0; row < K_under; ++row) {
                double dy_k_under = 0;
                for (int col = 0; col < K_under; ++col) {
                    dy_k_under += R_under[row][col] * (double)(all_m_under[i][col] - all_m_under[hat_i][col]) / 2.0;
                }
                
                // ガード節: ゼロ除算（特異点）の回避
                if (abs(dy_k_under) < 1e-9) {
                    // SSD効果が消失したため、高SNR近似におけるK=1のBER（1 / (4 * EbN0_lin * log2 M)）に近い値を上限とする
                    // ここでは計算破綻を防ぐため、非常に大きなBER（0.5 = 誤り率最大）あるいは、
                    // グラフ上目立たない程度の大きな値を返してスキップする。
                    // 論文のグラフ表現に合わせ、発散を避けるためこのペアの寄与を制限するか、
                    // あるいは非常に高いBERを返して異常値を表現する。
                    return 0.5; 
                }
                prod_inv_dy2_under *= (1.0 / (dy_k_under * dy_k_under));
            }

            double_sum_under += (double)kappa_under * prod_inv_dy2_under;
        }
    }

    // 3. 最終的な正規化: coef * (sum / (K * n_bit))
    return new_coefficient * (double_sum_under / (double)(K_under * n_bit_under));
}

int main(int argc, char* argv[]) {
    if (argc < 4) {
        cout << "Usage: ./theory_general <K> <n_bit> <EbN0_dB>" << endl;
        return 1;
    }

    int K_under = stoi(argv[1]);
    int n_bit_under = stoi(argv[2]);
    double EbN0_dB_under = stod(argv[3]);
    double start_th = 0.1; // 0度での発散を避けるため
    double end_th = 44.9;   // 45度での発散を避けるため
    double step_th = 0.01; // 刻み値を0.01度に固定

    cout << fixed << setprecision(6);
    cout << "--- Generalized SSD Theory Analysis ---" << endl;
    cout << "K: " << K_under << ", M: " << pow(2, n_bit_under) << ", Eb/N0: " << EbN0_dB_under << " dB" << endl;
    cout << "---------------------------------------" << endl;
    cout << " theta [deg] |      BER_theory" << endl;
    cout << "-------------|-------------------------" << endl;

    string filename = "theory_general_corrected_K" + to_string(K_under) + "_M" + to_string((int)pow(2, n_bit_under)) + "_EbN0" + to_string((int)EbN0_dB_under) + ".csv";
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
