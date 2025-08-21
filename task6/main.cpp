#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <iomanip>

using namespace std;

//print matrix
void print_array(vector<vector<double>>& arr, int precision)
{
    cout<<fixed<<setprecision(precision);
    for(vector<double> row:arr)
    {
        for(double number:row)
            cout<<setw(10)<<number;
        cout<<endl;
    }
    cout<<endl;
}

//print vector
void print_vector(vector<double>& vec, int precision)
{
    //cout<<fixed<<setprecision(precision);
    for(double number:vec)
        cout<<number<<"  ";
    cout<<endl;
}

double trapezoidal_integral(vector<double>& x, vector<double>& y, double a, double b) {
    double integral=0;
    int N=x.size()-1, i;
    
    integral=y[0]+y[N];
    for(i=1;i<N;i++)
        integral+=(2*y[i]);
    integral*=(b-a)/(2*N);

    return integral;
}

double simpson_integral(vector<double>& x, vector<double>& y, double a, double b) {
    double integral=0;
    int N=x.size()-1, i;
    
    integral=y[0]+y[N];
    for(i=1;i<N;i++) {
        if(i%2==0)
            integral+=(2*y[i]);
        else
            integral+=(4*y[i]);
    }
    integral*=(b-a)/(3*N);

    return integral;
}

int main()
{
    //[0, p/2] 11 points
    vector<double> x, y;
    double a, b, step, iter, integral=0;
    int N, points, i;

    points=11;
    a=0;
    b=M_PI_2;
    N=points-1;
    step=(b-a)/double(N);

    for(iter=a;iter<=b;iter+=step) {
        x.push_back(iter);
        y.push_back(sin(iter));
    }

    cout<<setprecision(20);
    cout<<"Trapezoidal Integral: "<<trapezoidal_integral(x,y,a,b)<<" | Error: "<<fabs(trapezoidal_integral(x,y,a,b)-1)<<endl;
    cout<<"Simpson Integral: "<<simpson_integral(x,y,a,b)<<" | Error: "<<fabs(simpson_integral(x,y,a,b)-1)<<endl;

    return 0;
}
