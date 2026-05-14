#ifndef CHANNEL_HPP
#define CHANNEL_HPP

#include <complex>
#include <random>

class Channel {
public:
    Channel();
    std::complex<double> generate_fading();
    std::complex<double> add_noise(std::complex<double> signal, double sigma);

private:
    std::mt19937 gen;
    std::normal_distribution<double> dist;
};

#endif
