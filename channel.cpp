#include "channel.hpp"
#include <cmath>

Channel::Channel() : gen(std::random_device{}()), dist(0.0, 1.0) {}

std::complex<double> Channel::generate_fading() {
    // 平均電力 E[|h|^2] = 1 の複素ガウス雑音
    return std::complex<double>(dist(gen) / std::sqrt(2.0), dist(gen) / std::sqrt(2.0));
}

std::complex<double> Channel::add_noise(std::complex<double> signal, double sigma) {
    return signal + std::complex<double>(sigma * dist(gen), sigma * dist(gen));
}
