#include "../src/Background_Metric/schwarzschild_hyperboloidal.hpp"
#include "../src/Basic_Structs/tensors.hpp"
#include <random>
#include <iostream>
using std::cout;
using std::endl;

int main()
{
    Schwarzschild_Hyperboloidal schw(1.0);
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<double> dist(2.0, 200.0);
    std::uniform_real_distribution<double> theta(1e-10, M_PI);
    std::uniform_real_distribution<double> phi(0.0, 2.0*M_PI);

    Vec4 x{};
    tens44 ricci{};
    double max_err = 0.0;

    for(int i = 0; i<100; ++i)
    {   
        double r = dist(gen);
        double th = theta(gen);
        double ph = phi(gen);
        x.data[0] =0.0;
        x.data[1] = r;
        x.data[2] = th;
        x.data[3] = ph;

        schw.ricci_4d_dd(x, ricci);

        double abs_sum = 0.0;

        for(int j=0; j<4; ++j)
        {
            for(int k=0; k<4; ++k)
            {
                abs_sum += fabs(ricci.data[j][k]);
            }
        }

        max_err = std::max(max_err, abs_sum);
    }

    cout<<"maximum error = "<<max_err<<endl;
    
}