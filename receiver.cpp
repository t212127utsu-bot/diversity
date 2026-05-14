#include "receiver.hpp"
#include <cmath>

Receiver::Receiver(int n_bit) : n_bit(n_bit) {
    M = std::pow(2, n_bit);
    generate_constellation();
}

void Receiver::generate_constellation() {
    if (n_bit == 1) {
        constellation = {{-1.0, 0.0}, {1.0, 0.0}};
    } else {
        int m_root = (int)std::sqrt(M);
        double scaling = std::sqrt(3.0 / (2.0 * (M - 1.0)));
        for (int i = 0; i < m_root; i++) {
            for (int j = 0; j < m_root; j++) {
                constellation.push_back({(2.0 * i - (m_root - 1)) * scaling, (2.0 * j - (m_root - 1)) * scaling});
            }
        }
    }
}

int Receiver::detect(std::complex<double> z, double h_sq_sum, int L) const {
    double min_dist = 1e18;
    int rx_idx = 0;
    double scale = 1.0 / std::sqrt((double)L);

    for (int i = 0; i < M; i++) {
        // 合成後の期待信号点との距離を計算
        double d = std::norm(z - h_sq_sum * (constellation[i] * scale));
        if (d < min_dist) {
            min_dist = d;
            rx_idx = i;
        }
    }
    return rx_idx;
}
