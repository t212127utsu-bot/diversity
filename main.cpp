#include <iostream>
#include <vector>
#include <cmath>
#include <complex>
#include <iomanip>
#include <random>
#include <fstream>
#include <string>
#include <Eigen/Dense>

using namespace std;
using namespace Eigen;

const double PI = 3.14159265358979323846;

// --- 組み合わせ計算 ---
double combination(int n, int k) {
    if (k > n || k < 0) return 0;
    return std::tgamma(n + 1) / (std::tgamma(k + 1) * std::tgamma(n - k + 1));
}

// --- 理論式 (レイリーフェージング下でのMRC特性) ---
double get_Theory_BER(double EbN0dB, int L, int n_bit) {
    double M = pow(2, n_bit);
    double EbN0_lin = pow(10.0, 0.1 * EbN0dB);
    
    // 枝ごとの平均SNR (gamma_c) 
    // 全エネルギーEbをL個の枝で分ける前提
    double gamma_c = EbN0_lin / (double)L; 
    if(n_bit > 1) { 
        // QAMの場合のシンボルあたりエネルギーから枝ごとのSNRを算出
        gamma_c = (3.0 * n_bit * EbN0_lin) / (2.0 * (M - 1.0) * (double)L);
    }
    
    double mu = sqrt(gamma_c / (1.0 + gamma_c));
    double ber_sum = 0;
    for(int l = 0; l < L; l++) {
        ber_sum += combination(L - 1 + l, l) * pow((1.0 + mu) / 2.0, l);
    }
    
    // QAMの係数補正
    double coef = (n_bit == 1) ? 1.0 : (4.0 / n_bit) * (1.0 - 1.0 / sqrt(M));
    return coef * pow((1.0 - mu) / 2.0, L) * ber_sum;
}

// --- シミュレーション部 ---
double run_simulation(double EbN0dB, int L, int n_bit, long long trials) {
    int M = pow(2, n_bit);
    double EbN0_lin = pow(10.0, 0.1 * EbN0dB);
    double EsN0_lin = EbN0_lin * (double)n_bit;
    
    // ノイズ標準偏差（枝数Lに依存させない標準定義）
    // 分散 sigma^2 = N0 / 2 = 1 / (2 * Es/N0)
    double sigma = sqrt(1.0 / (2.0 * EsN0_lin));

    random_device rd;
    mt19937 gen(rd());
    normal_distribution<double> n_dist(0.0, 1.0);
    uniform_int_distribution<int> sym_dist(0, M - 1);

    // シンボル配置の生成
    vector<complex<double>> constel;
    if (n_bit == 1) {
        constel = {{-1.0, 0.0}, {1.0, 0.0}};
    } else {
        int m_root = (int)sqrt(M);
        // 平均電力を1に正規化するためのスケーリング係数
        double scaling = sqrt(3.0 / (2.0 * (M - 1.0)));
        for (int i = 0; i < m_root; i++) {
            for (int j = 0; j < m_root; j++) {
                constel.push_back({(2.0 * i - (m_root - 1)) * scaling, (2.0 * j - (m_root - 1)) * scaling});
            }
        }
    }

    long long error_bits = 0;

    for (long long t = 0; t < trials; t++) {
        int tx_idx = sym_dist(gen);
        
        // 【修正点】送信信号の電力を L 分割する
        // これにより、全アンテナの合計送信電力が constel の平均電力（=1）と一致する
        complex<double> s_val = constel[tx_idx] / sqrt((double)L);
        
        complex<double> z = 0;
        double h_sq_sum = 0;

        // L個の枝に対して独立にフェージングと雑音を重畳
        for(int l=0; l<L; l++) {
            // 各枝の複素チャネル係数 h (平均電力 E[|h|^2] = 1)
            complex<double> h(n_dist(gen)/sqrt(2.0), n_dist(gen)/sqrt(2.0));
            // 各枝の独立な複素ガウス雑音 n
            complex<double> n(sigma*n_dist(gen), sigma*n_dist(gen));
            
            // 受信信号 y = h*s + n
            complex<double> y = h * s_val + n;
            
            // 最大比合成 (MRC): z = Σ h* * y
            z += std::conj(h) * y;
            h_sq_sum += std::norm(h);
        }

        // 最尤判定
        double min_dist = 1e18;
        int rx_idx = 0;
        for(int i = 0; i < M; i++) {
            // 受信後の合成チャネルにおける信号点は (h_sq_sum * s_val)
            // ここでは s_val に既に 1/sqrt(L) が含まれているため、constel[i] にも適用して比較
            double d = std::norm(z - h_sq_sum * (constel[i] / sqrt((double)L)));
            if(d < min_dist) {
                min_dist = d;
                rx_idx = i;
            }
        }
        
        // 簡易的な誤りビット数計算（厳密なグレイ符号化が必要な場合は要修正、今回はシンボル誤りベースで近似）
        if(tx_idx != rx_idx) error_bits++; 
    }
    // BERとして返却（ビット誤り率近似）
    return (double)error_bits / (trials * (double)n_bit);
}

int main() {
    int MODE, L, n_bit;
    long long trials = 0;
    cout << "MODE? (Sim:0, Theory:1) : "; cin >> MODE;
    cout << "L (Diversity) : "; cin >> L;
    cout << "n_bit (BPSK:1, 4QAM:2, 16QAM:4) : "; cin >> n_bit;
    if (MODE == 0) { cout << "Trials : "; cin >> trials; }

    string basePath = "C:\\Users\\Ide Nanako\\Desktop\\kenkyu\\";
    string modName = (n_bit == 1) ? "BPSK" : (n_bit == 2) ? "4QAM" : "16QAM";
    string filename = ((MODE == 1) ? "theory_" : "sim_") + modName + "_L" + to_string(L) + ".csv";
    string fullPath = basePath + filename;

    ofstream ofs(fullPath, ios::out | ios::trunc);
    if (!ofs) { cerr << "Error: Check if path exists!" << endl; return 1; }

    cout << "\nEb/N0[dB], Result_BER" << endl;
    cout << "----------------------------------------" << endl;
    ofs << "Eb/N0[dB],Result_BER" << endl;
    cout << fixed << setprecision(8);

    for (double db = 0.0; db <= 20.0; db += 1.0) {
        double result = (MODE == 1) ? get_Theory_BER(db, L, n_bit) : run_simulation(db, L, n_bit, trials);
        cout << setw(8) << (int)db << "    , " << result << endl;
        ofs << db << "," << result << endl;
        ofs.flush();
    }

    ofs.close();
    cout << "----------------------------------------" << endl;
    cout << "Saved: " << fullPath << endl;
    return 0;
}