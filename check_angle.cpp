#include <iostream>
#include <cmath>
#include <iomanip>

using namespace std;

int main() {
    int M = 8;
    double max_min_dp2 = -1;
    double opt_theta = 0;

    for (double th = 0.1; th < 45.0; th += 0.01) {
        double rad = th * M_PI / 180.0;
        double c = cos(rad);
        double s = sin(rad);
        
        double min_dp2 = 1e9;
        
        for (int dx1 = 0; dx1 < M; ++dx1) {
            for (int dx2 = -(M-1); dx2 < M; ++dx2) {
                if (dx1 == 0 && dx2 == 0) continue;
                
                double dy1 = dx1 * c - dx2 * s;
                double dy2 = dx1 * s + dx2 * c;
                double dp2 = (dy1 * dy2) * (dy1 * dy2);
                
                if (dp2 < min_dp2) {
                    min_dp2 = dp2;
                }
            }
        }
        
        if (min_dp2 > max_min_dp2) {
            max_min_dp2 = min_dp2;
            opt_theta = th;
        }
    }

    cout << "Max-Min Product Distance Angle: " << fixed << setprecision(2) << opt_theta << " deg" << endl;
    
    // Also let's check what angle minimizes the sum of 1/dp2 (the simplified f(R) without kappa)
    double min_f = 1e18;
    double opt_theta_f = 0;
    
    for (double th = 0.1; th < 45.0; th += 0.01) {
        double rad = th * M_PI / 180.0;
        double c = cos(rad);
        double s = sin(rad);
        
        double f_sum = 0;
        
        for (int dx1 = -(M-1); dx1 < M; ++dx1) {
            for (int dx2 = -(M-1); dx2 < M; ++dx2) {
                if (dx1 == 0 && dx2 == 0) continue;
                
                double dy1 = dx1 * c - dx2 * s;
                double dy2 = dx1 * s + dx2 * c;
                double dp2 = (dy1 * dy2) * (dy1 * dy2);
                
                f_sum += 1.0 / dp2;
            }
        }
        
        if (f_sum < min_f) {
            min_f = f_sum;
            opt_theta_f = th;
        }
    }
    
    cout << "Angle that minimizes sum(1/dp^2) without kappa: " << fixed << setprecision(2) << opt_theta_f << " deg" << endl;

    return 0;
}
