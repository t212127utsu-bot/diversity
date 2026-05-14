#include "transmitter.hpp"
#include <cmath>

Transmitter::Transmitter(int n_bit) : n_bit(n_bit) {
    M = std::pow(2, n_bit);
    generate_constellation();
}

void Transmitter::generate_constellation() {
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

std::complex<double> Transmitter::get_symbol(int index, int L) const {
    // 全送信電力を1に保つため L で割る
    return constellation[index] / std::sqrt((double)L);
}
