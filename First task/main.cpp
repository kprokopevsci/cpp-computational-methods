#include <iostream>
#include <cmath>
#include <fstream>

const double Pi = acos(-1);

const int N = 500; // число пространственных точек
const double x0 = 0., x1 = 1.; // отрезок
const double dx = (x1-x0)/double(N); // пространственное разрешение
const double dt = 0.001; // временное разрешение
const double T = 0.25; // конечное время
const int K = int(T/dt); //число временных точек
const double a = -2.; // скорость
double U0 (double x) // нач условия (t = 0)
{
    return 1. - x;
}

double G2 (double t) // граничные условия (x = 1)
{
    return 2.;
}


int main(int argc, const char * argv[])
{
    double t = 0;
    double U1[N+1], U2[N+1], X[N+1];
    //Явная схема
    for (int i = 0; i <= N; i ++)
    {
        X[i] = x0 + i*dx;
        U1[i] = U0(X[i]);
    }
   
    for (int k = 0; k < K; k++)
    {
        t = t + dt;
        for (int i = 0; i < N; i++)
        {
            U2[i] = U1[i] - a*dt/dx*(U1[i+1] - U1[i]);
        }
        U2[N] = G2(t);
        for (int i = 0; i <= N; i++)
        {
            U1[i] = U2[i];
        }
    }
    
    std::ofstream File;
    File.open("/Users/prokopevkonstantin/Desktop/Programing/Computational methods/First task for computational methods/First task for computational methods/Solution1.txt",std::ios::out);
    if (!File.is_open())
    {
        std::cout << "Error!" << std::endl;
        return 1;
    }
    for (int i = 0; i <= N; i ++)
    {
        File << X[i] << "\t" << U2[i] << std::endl;
    }
    File.close();
    
    
    //Неявная схема
    t = 0;
    for (int i = 0; i <= N; i ++)
    {
        U1[i] = U0(X[i]);
    }
    
    for (int k = 0; k < K; k++)
    {
        t = t + dt;
        U2[N] = G2(t);
        for (int i = N-1; i >= 0; i--)
        {
            U2[i] = (U1[i]*dx - a*dt*(U2[i+1]))/(dx-a*dt);
        }
        for (int i = 0; i <= N; i++)
        {
            U1[i] = U2[i];
        }
    }
    
    File.open("/Users/prokopevkonstantin/Desktop/Programing/Computational methods/First task for computational methods/First task for computational methods/Solution2.txt",std::ios::out);
    if (!File.is_open())
    {
        std::cout << "Error!" << std::endl;
        return 1;
    }
    for (int i = 0; i <= N; i ++)
    {
        File << X[i] << "\t" << U2[i] << std::endl;
    }
    File.close();
    
    return 0;
}
