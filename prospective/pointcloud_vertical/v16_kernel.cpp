// Conditional three-state t4 HMM. Forward filter scores and analytic likelihood gradient.
#include <cmath>
#include <algorithm>
#include <vector>

struct Row {
    double P[3][3], f[3], pred[3], mu[3], inv[3], norm;
};
extern "C" double hmm(int n, const double* x, const double* p, int mode,
                      double* g, double* nll, double* filter) {
    const bool staying=(mode==1||mode==3), emission=(mode==2||mode==3);
    const bool iid=(mode==4), zero=(mode==5);
    std::vector<Row> cache(n);
    double total=0;
    for(int i=0;i<n;i++) {
        auto& r=cache[i];
        const double *v=x+6*i;
        const double y=v[0],u=v[1],h=v[2];
        const int q=17+8*int(v[3]);
        const bool reset=i==0||iid||v[4]!=0;
        auto a=filter+3*i;
        for(int j=0;j<3;j++) {
            double m=j==1||zero?0:(j-1)*std::exp(p[10+j/2]+u+(emission?p[q+3+j/2]:0.));
            const double inv=std::exp(-p[12+j]-p[15]*u-p[16]*h-(emission?p[q+5+j]:0.));
            const double z=(y-m)*inv;
            r.mu[j]=m; r.inv[j]=inv;
            const double b=1.+.25*z*z;
            r.f[j]=.375*inv/(b*b*std::sqrt(b));
            r.pred[j]=0.;
        }
        for(int k=0;k<(reset?1:3);k++) {
            int b=reset?6:2*k;
            double *pr=r.P[k];
            pr[0]=p[b]+p[8]*h; pr[1]=0.; pr[2]=p[b+1]+p[9]*h;
            if(!reset&&staying)pr[k]+=p[q+k];
            const double maxlog=std::max(pr[0],std::max(pr[1],pr[2]));
            double s=0.;
            for(int j=0;j<3;j++)s+=(pr[j]=std::exp(pr[j]-maxlog));
            for(int j=0;j<3;j++){
                pr[j]/=s;
                r.pred[j]+=(reset?1.:a[k-3])*pr[j];
            }
        }
        r.norm=0.;
        for(int j=0;j<3;j++)r.norm+=(a[j]=r.pred[j]*r.f[j]);
        total+=(nll[i]=-std::log(r.norm));
        for(int j=0;j<3;j++)a[j]/=r.norm;
    }
    // Scaled backward messages are needed only for the derivative.
    double beta[3]={1.,1.,1.};
    for(int i=n-1;i>=0;i--){
        auto& r=cache[i];
        const double *v=x+6*i;
        const double y=v[0],u=v[1],h=v[2];
        const int q=17+8*int(v[3]);
        const bool reset=i==0||iid||v[4]!=0;
        auto a=filter+3*i;
        double w[3];
        for(int j=0;j<3;j++){
            const double post=a[j]*beta[j];
            const double z=(y-r.mu[j])*r.inv[j];
            const double den=5.*post/(4.+z*z);
            const double ds=post-den*z*z;
            if(j!=1&&!zero){
                const double dm=-den*z*r.inv[j]*r.mu[j];
                g[10+j/2]+=dm;
                if(emission)g[q+3+j/2]+=dm;
            }
            g[12+j]+=ds;g[15]+=ds*u;g[16]+=ds*h;
            if(emission)g[q+5+j]+=ds;
            w[j]=r.f[j]*beta[j]/r.norm;
        }
        for(int k=0;k<(reset?1:3);k++){
            const int b=reset?6:2*k;
            const double* pr=r.P[k];
            const double l=pr[0]*w[0]+pr[1]*w[1]+pr[2]*w[2];
            const double prev=reset?1.:a[k-3];
            const double d0=prev*pr[0]*(l-w[0]),d2=prev*pr[2]*(l-w[2]);
            g[b]+=d0;g[b+1]+=d2;g[8]+=h*d0;g[9]+=h*d2;
            if(!reset&&staying)g[q+k]+=prev*pr[k]*(l-w[k]);
            beta[k]=l;
        }
        if(reset)beta[0]=beta[1]=beta[2]=1.;
    }
    return total;
}
