#include<stdio.h>
#include<stdbool.h>
#include<math.h>
#define h 1e-6
#define Abs(x) ((x)>=0?(x):-(x))

static double f(const double x) {
    // write your function here!!
    return (x*x*x-2*x-5);
}

static double false_position(double xl, double xu) {
    if (f(xl)*f(xu)>0) {
        printf("Please change the range and try again!\n");
        return NAN;
    }

    double err= 100;
    bool done= false;
    double xr_old;
    while (err>1e-8) {
        const double xr= (xl*f(xu)-xu*f(xl))/(f(xu)-f(xl));
        // printf("%.4lf %.4lf %.4lf %.4lf %.4lf\n",xl,f(xl),xu,f(xu),xr);

        if (done) {
            err= Abs(xr-xr_old);
        }
        else {
            done= true;
        }

        if (f(xl)*f(xr)>0) {
            xl=xr;
        }
        else if (f(xl)*f(xr)<0) {
            xu=xr;
        }
        else {
            return xr;
        }

        xr_old= xr;

        if (err<1e-8) {
            return xr;
        }
    }
    return NAN;
}

static double m_false_position(double xl, double xu) {
    double xl_old= xl;
    double xu_old= xu;

    double fl= f(xl);
    double fu= f(xu);

    if (fl*fu>0) {
        printf("Please change the range and try again!\n");
        return NAN;
    }

    double err= 100;
    bool done= false;
    double xr_old;
    int l_cnt=1, u_cnt=1;

    while (err>1e-8) {
        xl_old= xl;
        xu_old= xu;

        const double xr= (xl*fu-xu*fl)/(fu-fl);
        // printf("%.4lf %.4lf %.4lf %.4lf %.4lf\n",xl,fl,xu,fu,xr);
        if (done) {
            err= Abs(xr-xr_old);
        }
        else {
            done= true;
        }

        if (fl*f(xr)>0) {
            xl=xr;
            fl=f(xr);
        }
        else if (fl*f(xr)<0) {
            xu=xr;
            fu=f(xr);
        }
        else {
            return xr;
        }

        xr_old= xr;

        if (err<1e-8) {
            return xr;
        }

        if (xl==xl_old) {
            l_cnt++;
            u_cnt=1;

            if (l_cnt==3) {
                fl/=2;
                l_cnt=1;
            }
            continue;
        }
        else if (xu==xu_old) {
            u_cnt++;
            l_cnt=1;

            if (u_cnt==3) {
                fu/=2;
                u_cnt=1;
            }
            continue;
        }
    }
    return NAN;
}

static double df(const double x) {
    return ((f(x-2*h)-8*f(x-h)+8*f(x+h)-f(x+2*h))/(12*h));
}

static double ddf(const double x) {
    return ((-f(x-2*h)+16*f(x-h)-30*f(x)+16*f(x+h)-f(x+2*h))/(12*h*h));
}

static double newton_solve(const double x0) {
    if (Abs(df(x0))>1e-9 && Abs(ddf(x0)/(2*df(x0)))<1) {
        double err=100;
        double xi=x0,xi_1=0;
        int it=0;
        while (err>1e-8) {
            if (it==100000 && err>1e-8) {
                printf("Didn't converge! Try another guess.\n");
                return NAN;
            }
            if (Abs(df(xi))<1e-9) {
                printf("Cannot solve!\nf'(x)~0! Try another guess.\n");
                return NAN;
            }
            xi_1=xi-f(xi)/df(xi);
            err=Abs(xi-xi_1);
            xi=xi_1;
            it++;
        }
        return xi_1;
    }
    printf("Cannot solve! Try another guess.\n");
    return NAN;
}

static double modified_solve(double xl, double xu) {
    double xl_old= xl;
    double xu_old= xu;

    double fl= f(xl);
    double fu= f(xu);

    if (fl*fu>0) {
        return newton_solve((xl+xu)/2);
    }

    double err= 100;
    bool done= false;
    double xr_old;
    int l_cnt=1, u_cnt=1;

    int it=0;

    while (err>1e-8 && it<5) {
        xl_old= xl;
        xu_old= xu;

        const double xr= (xl*fu-xu*fl)/(fu-fl);
        // printf("%.4lf %.4lf %.4lf %.4lf %.4lf\n",xl,fl,xu,fu,xr);
        if (done) {
            err= Abs(xr-xr_old);
        }
        else {
            done= true;
        }

        if (fl*f(xr)>0) {
            xl=xr;
            fl=f(xr);
        }
        else if (fl*f(xr)<0) {
            xu=xr;
            fu=f(xr);
        }
        else {
            return xr;
        }

        xr_old= xr;

        if (err<1e-8) {
            return xr;
        }

        if (xl==xl_old) {
            l_cnt++;
            u_cnt=1;

            if (l_cnt==3) {
                fl/=2;
                l_cnt=1;
            }
            continue;
        }
        else if (xu==xu_old) {
            u_cnt++;
            l_cnt=1;

            if (u_cnt==3) {
                fu/=2;
                u_cnt=1;
            }
            continue;
        }
        it++;
    }

    return newton_solve((xl+xu)/2);
}

int main() {
    printf("%.6lf\n",modified_solve(3,4));
}