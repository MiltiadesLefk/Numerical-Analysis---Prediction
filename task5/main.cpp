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

//sort x and y in ascending order for divided differences
void bubbleSort(vector<double>& x, vector<double>& y) {
    int n = x.size(), i, j;
    bool swapped;

    for (i=0;i<n-1;i++) {
        swapped = false;
        for (j=0;j<n-i-1;j++) {
            if (x[j]>x[j+1]) {
                swap(x[j], x[j+1]); //swap x
                swap(y[j], y[j+1]); //swap y because they are a pair
                swapped=true;
            }
        }
        if (!swapped)   //vector is already sorted
            break;
    }
}

void construct_dd(vector<double>& x, vector<double>& y, vector<vector<double>>& dd) {
    vector<double> row;
    int n=x.size();
    int i, j;

    bubbleSort(x,y);

    row=y;
    row.pop_back();
    dd.push_back(row);
    for(i=0;i<n-1;i++) {
        for(j=1;j<row.size();j++) {
            row[j-1]=(row[j]-row[j-1])/(x[j+i]-x[j-1]);    //calculate new vector of divided differences
        }
        row.pop_back();
        dd.push_back(row);  //push it to the matrix
    }
}

double polynomial_interpolation(vector<vector<double>>& dd, vector<double>& x, double angle) {
    double result;
    double iter;

    double y=0, add;
    bool negative=false;
    bool p=false;

    if(angle<0) {   //if x is negative, take advantage of periodicity of sin where sin(-x)=-sin(x)
        angle*=-1;
        negative=true;
    }
    //if x is out of initial bounds (xe[0,pi]), take advantage of periodicity of sin where sin(x)=sin(x-2kpi)
    while (angle > 2*M_PI) {
        angle-=(2*M_PI);
    }
    if(angle>M_PI) {
        angle-=M_PI;
        p=true;
    }

    y+=dd[0][0];    //first element of y
    for(int i=1;i<dd.size()-1;i++) {
        add=dd[i][0];   //first elements of each divided difference
        for(int j=0;j<i;j++) {
            add*=(angle-x[j]); //multiply with x-xj
        }
        y+=add; //add to y
    }

    if(negative)
        y=-y;
    if(p)
        y=-y;
    return y;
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

double least_square(vector<double>& factors, double x) {
    double y=0;
    bool negative=false;
    bool p=false;
    
    if(x<0) {   //if x is negative, take advantage of periodicity of sin where sin(-x)=-sin(x)
        x*=-1;
        negative=true;
    }
    //if x is out of initial bounds (xe[0,pi]), take advantage of periodicity of sin where sin(x)=sin(x-2kpi)
    while (x > 2*M_PI) {
        x-=(2*M_PI);
    }
    if(x>M_PI) {
        x-=M_PI;
        p=true;
    }

    y+=(factors[0]*pow(x,2));
    y+=(factors[1]*x);
    y+=factors[2];
    if(negative)
        y=-y;
    if(p)
        y=-y;
    return y;
}

void least_square_factors(vector<double>& x, vector<double>& y, vector<double>& factors) {
    vector<vector<double>> A;
    vector<double> b;
    vector<double> abc;
    vector<double> row;
    double iter;
    int n, i, j, m;

    n=x.size();
    m=3;    //2nd grade polynomial
    vector<vector<double>> At(m, vector<double>(n, 0));
    vector<vector<double>> AtA(m, vector<double>(m, 0));
    vector<double> Atb(m, 0);

    //y=ax^2+bx+c
    for(i=0;i<n;i++) {
        for(j=2;j>=0;j--) {
            row.push_back(pow(x[i], j));
        }
        A.push_back(row);
        row.clear();
        b.push_back(y[i]);
    }

    transpose(A, At);
    At_mult_A(A, At, AtA);
    At_mult_b(At, b, Atb);

    vector<vector<double>> P(m, vector<double>(m, 0));  //initialize P
    vector<vector<double>> L(m, vector<double>(m, 0));  //initialize L
    vector<vector<double>> U(m, vector<double>(m, 0));  //initialize U

    copy(AtA.begin(), AtA.end(), U.begin());    //U=A

    pa_lu(U,P,L);   //get PA=LU decomposition

    ax_b(P,L,U,Atb,factors);    //solve Ax=b using PA=LU
}

double splines(vector<double> splines_factors, vector<double>& x, double value) {
    double y=0;
    bool negative=false;
    bool p=false;
    int position=0;
    
    if(value<0) {   //if x is negative, take advantage of periodicity of sin where sin(-x)=-sin(x)
        value*=-1;
        negative=true;
    }
    //if x is out of initial bounds (xe[0,pi]), take advantage of periodicity of sin where sin(x)=sin(x-2kpi)
    while (value > 2*M_PI) {
        value-=(2*M_PI);
    }
    if(value>M_PI) {
        value-=M_PI;
        p=true;
    }

    while(position<x.size()-1 && value>=x[position]) {
        position++;
    }

    y+=splines_factors[4*position]*pow(value,3);
    y+=splines_factors[4*position+1]*pow(value,2);
    y+=splines_factors[4*position+2]*value;
    y+=splines_factors[4*position+3];

    if(negative)
        y=-y;
    if(p)
        y=-y;
    return y;
}

void splines_factors(vector<double>& x, vector<double>& y, vector<double>& factors) {
    int n=x.size(), i, j;
    int n_splines=n-1;
    vector<double> row(4*n_splines, 0);
    vector<double> b;
    vector<vector<double>> A;

    for(i=0;i<n_splines;i++) {
        row[4*i]=pow(x[i],3);
        row[4*i+1]=pow(x[i],2);
        row[4*i+2]=x[i];
        row[4*i+3]=1;
        b.push_back(y[i]);
        A.push_back(row);
        for(j=0;j<4*n_splines;j++)
            row[j]=0;
    }

    for(i=0;i<n_splines;i++) {
        row[4*i]=pow(x[i+1],3);
        row[4*i+1] =pow(x[i+1],2);
        row[4*i+2]=x[i+1];
        row[4*i+3]=1;
        b.push_back(y[i+1]);
        A.push_back(row);
        for(j=0;j<4*n_splines;j++)
            row[j]=0;
    }

    for (i=0;i<n-2;i++) {
        row[4*i]=3*pow(x[i],2);
        row[4*i+1]= 2*x[i];
        row[4*i+2]= 1;
        row[4*(i+1)]=-3*pow(x[i],2);
        row[4*(i+1)+1]=-2*x[i];
        row[4*(i+1)+2]=-1;
        b.push_back(0);
        A.push_back(row);
        for(j=0;j<4*n_splines;j++)
            row[j]=0;
    }

    for (i=0;i<n-2;i++) {
        row[4*i]=3*x[i];
        row[4*i+1]=1;
        row[4*(i+1)]=-3*x[i];
        row[4*(i+1)+1]=-1;
        b.push_back(0);
        A.push_back(row);
        for(j=0;j<4*n_splines;j++)
            row[j]=0;
    }
    row[0]=3*x[0];
    row[1]=1;
    b.push_back(0);
    A.push_back(row);
    for(j=0;j<4*n_splines;j++)
        row[j]=0;

    row[4*(n-2)]=3*x[n-1];
    row[4*(n-2)+1]=x[n-1];
    b.push_back(0);
    A.push_back(row);

    vector<vector<double>> P(4*n_splines, vector<double>(4*n_splines, 0));  //initialize P
    vector<vector<double>> L(4*n_splines, vector<double>(4*n_splines, 0));  //initialize L
    vector<vector<double>> U(4*n_splines, vector<double>(4*n_splines, 0));  //initialize U

    copy(A.begin(), A.end(), U.begin());    //U=A

    pa_lu(U,P,L);   //get PA=LU decomposition

    ax_b(P,L,U,b,factors);    //solve Ax=b using PA=LU
}

int main()
{
    vector<double> x = {0, M_PI/10, M_PI/6, M_PI/5, M_PI_4, 7*M_PI/24, M_PI/3, 5*M_PI/12, 11*M_PI/24, M_PI_2};
    vector<double> y;
    int m=3, n_splines=10-1, i;
    vector<vector<double>> dd;
    vector<double> ls_factors(m, 0);
    vector<double> sp_factors(4*n_splines, 0);
    double iter, angle;
    double sine,px, ls, sp;
    double min_px=10, min_ls=10, min_sp=10;
    double max_px=0, max_ls=0, max_sp=0;
    double diff_px, diff_sp, diff_ls;

    cout<<fixed<<setprecision(10);
    for(i=0;i<x.size();i++)
        y.push_back(sin(x[i]));
    construct_dd(x, y, dd);
    least_square_factors(x, y, ls_factors);
    splines_factors(x, y, sp_factors);

    for(i=0;i<x.size();i++) {
        sine=y[i];
        px=polynomial_interpolation(dd, x, x[i]);
        ls=least_square(ls_factors, x[i]);
        sp=splines(sp_factors, x, x[i]);
        diff_px=fabs(sine-px);
        diff_sp=fabs(sine-sp);
        diff_ls=fabs(sine-ls);
        cout<<"Angle: "<<x[i]<<"| Sin: "<<sine<<" | Polynomial Interpolation: "<<px<<" | Splines:" <<sp<<" | Least Squares: "<<ls<<endl;
        cout<<"Difference of Polynomial Interpolation: "<<diff_px<<" | Difference of Splines: "<<diff_sp<<" | Difference of Least Squares: "<<diff_ls<<endl<<endl;

        if(min_px>diff_px)
            min_px=diff_px;
        if(min_ls>diff_ls)
            min_ls=diff_ls;
        if(min_sp>diff_sp)
            min_sp=diff_sp;
        if(max_px<diff_px)
            max_px=diff_px;
        if(max_ls<diff_ls)
            max_ls=diff_ls;
        if(max_sp<diff_sp)
            max_sp=diff_sp;
    }
    cout<<"Difference of Polynomial Interpolation | Max: "<<max_px<<" | Min: "<<min_px<<endl;
    cout<<"Difference of Splines | Max: "<<max_sp<<" | Min: "<<min_sp<<endl;
    cout<<"Difference of Least Squares | Max: "<<max_ls<<" | Min: "<<min_ls<<endl;

    cout<<endl<<"--------------------------------------------------------------------------------------------------"<<endl;
    cout<<endl<<"200 points from -pi to pi: "<<endl;
    min_px=10;min_ls=10;min_sp=10;
    max_px=0;max_ls=0;max_sp=0;    
    for(iter=-M_PI;iter<M_PI;iter+=(M_PI/100.0)) {
        sine=sin(iter);
        px=polynomial_interpolation(dd, x, iter);
        ls=least_square(ls_factors, iter);
        sp=splines(sp_factors, x, iter);
        diff_px=fabs(sine-px);
        diff_sp=fabs(sine-sp);
        diff_ls=fabs(sine-ls);
        cout<<"Angle: "<<iter<<"| Sin: "<<sine<<" | Polynomial Interpolation: "<<px<<" | Splines:" <<sp<<" | Least Squares: "<<ls<<endl;
        cout<<"Difference of Polynomial Interpolation: "<<diff_px<<" | Difference of Splines: "<<diff_sp<<" | Difference of Least Squares: "<<diff_ls<<endl<<endl;
        
        if(min_px>diff_px)
            min_px=diff_px;
        if(min_ls>diff_ls)
            min_ls=diff_ls;
        if(min_sp>diff_sp)
            min_sp=diff_sp;
        if(max_px<diff_px)
            max_px=diff_px;
        if(max_ls<diff_ls)
            max_ls=diff_ls;
        if(max_sp<diff_sp)
            max_sp=diff_sp;
    }
    cout<<"Difference of Polynomial Interpolation | Max: "<<max_px<<" | Min: "<<min_px<<endl;
    cout<<"Difference of Splines | Max: "<<max_sp<<" | Min: "<<min_sp<<endl;
    cout<<"Difference of Least Squares | Max: "<<max_ls<<" | Min: "<<min_ls<<endl;
    

    return 0;
}
