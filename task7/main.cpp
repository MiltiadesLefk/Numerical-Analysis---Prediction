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

void transpose(vector<vector<double>>& A, vector<vector<double>>& At) {
    for (int i=0;i<A.size();i++) {
        for (int j=0;j<A[0].size();j++) {
            At[j][i]=A[i][j];
        }
    }
}

void At_mult_A(vector<vector<double>>& A, vector<vector<double>>& At, vector<vector<double>>& AtA) {
    int n=A[0].size();
    int m=A.size();

    for (int i=0;i<n;i++) {
        for (int j=0;j<n;j++) {
            for (int k = 0; k < m; ++k) {
                AtA[i][j]+=At[i][k]*A[k][j];
            }
        }
    }
}

void At_mult_b(vector<vector<double>>& At, vector<double>& b, vector<double>& Atb) {
    int n=At.size();
    int m=At[0].size();

    for (int i=0;i<n;i++) {
        for (int j=0;j<m;j++) {
            Atb[i]+=At[i][j]*b[j];
        }
    }
}

//back substitution
//solve Ux=c
void bs(vector<vector<double>>& U, vector<double>& x, vector<double>& c)
{
    int n=U.size(), i, j;
    for(i=n-1;i>=0;i--) //last row has one value, so x[n-1] is known
    {
        x[i]=c[i];
        for (j=i+1;j<n;j++)
            x[i]-=U[i][j]*x[j]; //find each x, since previous x is now known
        x[i]/=U[i][i];  //divide with element in U to get x
    }
}

//forward substitution
//solve Lc=pb
void fs(vector<vector<double>>& L, vector<double>& c, vector<double>& pb)
{
    int n=L.size();
    for(int i=0;i<n;i++)    //first row has one value, so x[0] is known
    {
        c[i]=pb[i];
        for(int j=0;j<i;j++)
            c[i]-=L[i][j]*c[j]; //find each c, since previous c is now known
        c[i]/=L[i][i];  //divide with element in L to get c
    }
}

//multiply a matrix with a vector
void multiply_mat_vec(vector<vector<double>>& matrix, vector<double>& vec, vector<double>& result)
{
    int n=vec.size();

    for(int i=0;i<n;i++)
        for(int j=0;j<n;j++)
            result[i]+=matrix[i][j]*vec[j];
}

/*
solve ax_b with PA=LU
Ax=b => PAx=Pb => LUx=Pb
set Ux=c
Lc=Pb
solve for c
unset Ux=c
solve for x
*/
void ax_b(vector<vector<double>>& P, vector<vector<double>>& L, vector<vector<double>>& U, vector<double>& b, vector<double>& x)
{
    int n=P.size();
    vector<double> pb(n,0);
    vector<double> c(n, 0);

    multiply_mat_vec(P, b, pb); //Pb=pb
    fs(L,c,pb);   //Lc=pb
    bs(U, x, c); //Ux=c
}

//PA=LU decomposition
void pa_lu(vector<vector<double>>&U, vector<vector<double>>&P, vector<vector<double>>&L)
{
    int i, j, row, column, n=U.size();
    double m, pivot;
    double max_p, max_pos;
    bool ch;

    for(i=0;i<n;i++)    //P diagonal is 1
        P[i][i]=1;

    for(column=0;column<n-1;column++)   //for each column of the matrix
    {
        ch=false;
        pivot=U[column][column];
        max_p=pivot;
        max_pos=column;

        for(row=column+1;row<n;row++)   //find max element of the column
        {
            if(fabs(max_p)<fabs(U[row][column]))
            {
                max_p=U[row][column];
                max_pos=row;
                ch=true;    //save if a max was found
            }
        }
        if(ch)  //if another element is max
        {
            swap(U[column], U[max_pos]);    //max went to pivot
            swap(P[column], P[max_pos]);    //update P
            pivot=U[column][column];        //update pivot
        }

        // Code added by AI - Check for near-zero pivot
        if (fabs(U[column][column]) < 1e-6) {
            cout << "Regularizing small pivot at position " << column << ".\n";
            U[column][column] = 1e-6; // Replace pivot with small value
        }

        for(row=column+1;row<n;row++)   //for earch row of the column
        {
            m=U[row][column]/pivot; //get the m type
            U[row][column]=m;   //keep m in the low triangle of U

            for(j=column+1;j<n;j++)
            {
                U[row][j]-=m*U[column][j];  //update U
            }
        }
    }
    for(i=0;i<n;i++)    //build L
        L[i][i]=1;
    for(row=1;row<n;row++)  //L is the lower triangle of U
        for(column=0;column<row;column++)
            L[row][column]=U[row][column];

    for(row=1;row<n;row++)  //remove lower triangle elements from U
        for(column=0;column<row;column++)
            U[row][column]=0;
}

double least_square(vector<double>& factors, double x, int grade) {
    double y=0;

    for(int i=0;i<=grade;i++) {
        y+=factors[i]*pow(x, grade-i);
    }

    return y;
}

void least_square_factors(vector<double>& x, vector<double>& y, vector<double>& factors, int grade) {
    vector<vector<double>> A;
    vector<double> b;
    vector<double> row;
    double iter;
    int n, i, j;

    n=x.size();
    vector<vector<double>> At(grade+1, vector<double>(n, 0.0));
    vector<vector<double>> AtA(grade+1, vector<double>(grade+1, 0.0));
    vector<double> Atb(grade+1, 0);

    for(i=0;i<n;i++) {
        for(j=grade;j>=0;j--) {
            row.push_back(pow(x[i], j));
        }
        A.push_back(row);
        row.clear();
        b.push_back(y[i]);
    }

    transpose(A, At);
    At_mult_A(A, At, AtA);
    At_mult_b(At, b, Atb);

    vector<vector<double>> P(grade+1, vector<double>(grade+1, 0.0));  //initialize P
    vector<vector<double>> L(grade+1, vector<double>(grade+1, 0.0));  //initialize L
    vector<vector<double>> U(grade+1, vector<double>(grade+1, 0.0));  //initialize U

    copy(AtA.begin(), AtA.end(), U.begin());    //U=A

    pa_lu(U,P,L);   //get PA=LU decomposition

    ax_b(P,L,U,Atb,factors);    //solve Ax=b using PA=LU
}

int main()
{
    vector<double> x = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10};
    vector<double> btc_y = {53973.27, 54620.51, 54766.73, 59587.86, 60287.57, 58348.82, 57688.90, 58506.25, 58472.88, 56161.59};
    vector<double> eth_y = {2570.09, 2662.91, 2703.67, 2724.43, 2553.25, 2610.02, 2599.60, 2683.35, 2336.59, 2458.72};
    int grade, i;
    double real_price, approach_price;
    cout<<fixed<<setprecision(5);


    cout<<"BTC PRICE:"<<endl;
    for(i=0;i<x.size();i++) {
        cout<<i+6<<"/08/2024: "<<btc_y[i]<<endl;
    }
    real_price=58894.11;
    cout<<endl<<"Real price for 16/08/2024: "<<real_price<<endl<<"Prediction for 16/08/2024:"<<endl;
    for(i=2;i<=4;i++) {
        grade=i;
        cout<<grade<<" grade polynomial: ";
        vector<double> ls_factors(grade+1, 0);
        least_square_factors(x, btc_y, ls_factors, grade);
        approach_price=least_square(ls_factors, 11, grade);
        cout<<approach_price<<" | Difference: "<<fabs(real_price-approach_price)<<" | "<<((approach_price*100.0)/real_price)-100<<" %"<<endl;
    }
    real_price=59012.79;
    cout<<endl<<"Real price for 20/08/2024: "<<real_price<<endl<<"Prediction for 20/08/2024:"<<endl;
    for(i=2;i<=4;i++) {
        grade=i;
        cout<<grade<<" grade polynomial: ";
        vector<double> ls_factors(grade+1, 0);
        least_square_factors(x, btc_y, ls_factors, grade);
        approach_price=least_square(ls_factors, 16, grade);
        cout<<approach_price<<" | Difference: "<<fabs(real_price-approach_price)<<" | "<<((approach_price*100.0)/real_price)-100<<" %"<<endl;
    }
    cout<<"------------------------------------------------------------------"<<endl;

    cout<<"ETH PRICE:"<<endl;
    for(i=0;i<x.size();i++) {
        cout<<i+6<<"/08/2024: "<<eth_y[i]<<endl;
    }
    real_price=2593.19;
    cout<<endl<<"Real price for 16/08/2024: "<<real_price<<endl<<"Prediction for 16/08/2024:"<<endl;
    for(i=2;i<=4;i++) {
        grade=i;
        cout<<grade<<" grade polynomial: ";
        vector<double> ls_factors(grade+1, 0);
        least_square_factors(x, eth_y, ls_factors, grade);
        approach_price=least_square(ls_factors, 11, grade);
        cout<<approach_price<<" | Difference: "<<fabs(real_price-approach_price)<<" | "<<((approach_price*100.0)/real_price)-100<<" %"<<endl;
    }
    real_price=2573.11;
    cout<<endl<<"Real price for 20/08/2024: "<<real_price<<endl<<"Prediction for 20/08/2024:"<<endl;
    for(i=2;i<=4;i++) {
        grade=i;
        cout<<grade<<" grade polynomial: ";
        vector<double> ls_factors(grade+1, 0);
        least_square_factors(x, eth_y, ls_factors, grade);
        approach_price=least_square(ls_factors, 16, grade);
        cout<<approach_price<<" | Difference: "<<fabs(real_price-approach_price)<<" | "<<((approach_price*100.0)/real_price)-100<<" %"<<endl;
    }

    return 0;
}
