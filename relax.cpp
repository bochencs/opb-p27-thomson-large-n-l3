#include <algorithm>
#include <cmath>
#include <vector>
#include <arm_neon.h>
using Vec = std::vector<double>;

double dot(const Vec& left, const Vec& right) {
    double result = 0;
    for (size_t pos=0; pos<left.size(); ++pos) result += left[pos]*right[pos];
    return result;
}

extern "C" double relax(double *data, int count, const double *group, int order,
                        const double *fixed, int extra, int steps, double tolerance) {
    int size=count*order+extra, stride=(size+3)&~3, dim=count*3;
    Vec points(data,data+dim), grad(dim), direction(dim), previous(dim), oldgrad(dim);
    Vec full(3*stride);
    std::vector<float> buffer(3*stride);
    float *fx=buffer.data(), *fy=fx+stride, *fz=fy+stride;
    bool fast=tolerance<0;
    tolerance=std::abs(tolerance);
    double *xx=full.data(), *yy=xx+stride, *zz=yy+stride;
    for (int idx=0;idx<extra;idx++) {
        xx[size-extra+idx]=fixed[3*idx]; yy[size-extra+idx]=fixed[3*idx+1]; zz[size-extra+idx]=fixed[3*idx+2];
    }
    double constant=0;
    for(int row=size-extra;row<size;row++) for(int col=0;col<row;col++) if(col>=size-extra){
        double dx=xx[row]-xx[col],dy=yy[row]-yy[col],dz=zz[row]-zz[col];
        constant+=1/std::sqrt(dx*dx+dy*dy+dz*dz);
    }
    auto evaluate=[&]() {
        for(int pos=0;pos<dim;pos+=3){
            double *pt=&points[pos];
            double scale=1/std::sqrt(pt[0]*pt[0]+pt[1]*pt[1]+pt[2]*pt[2]);
            for(int axis=0;axis<3;axis++) pt[axis]*=scale;
        }
        for(int op=0;op<order;op++){
            auto mat=group+9*op;
            for(int row=0;row<count;row++){
                auto pt=&points[row*3]; int idx=op*count+row;
                xx[idx]=mat[0]*pt[0]+mat[1]*pt[1]+mat[2]*pt[2];
                yy[idx]=mat[3]*pt[0]+mat[4]*pt[1]+mat[5]*pt[2];
                zz[idx]=mat[6]*pt[0]+mat[7]*pt[1]+mat[8]*pt[2];
            }
        }
        if(fast) for(int idx=0;idx<stride*3;idx++) buffer[idx]=full[idx];
        double energy=0;
        for(int row=0;row<count;row++){
            auto pt=&points[3*row];
            xx[row]=1e10;
            double gx=0,gy=0,gz=0,sum=0;
            if(fast){
                fx[row]=1e10f;
                float32x4_t ax={},ay={},az={};
                #pragma clang loop unroll_count(4)
                for(int col=0;col<stride;col+=4){
                    auto dx=vld1q_f32(fx+col)-float(pt[0]);
                    auto dy=vld1q_f32(fy+col)-float(pt[1]);
                    auto dz=vld1q_f32(fz+col)-float(pt[2]);
                    auto dist=dx*dx+dy*dy+dz*dz;
                    auto inv=vrsqrteq_f32(dist);
                    inv*=vrsqrtsq_f32(dist*inv,inv);
                    auto cube=inv*inv*inv;
                    ax+=dx*cube;ay+=dy*cube;az+=dz*cube;
                }
                gx=vaddvq_f32(ax);gy=vaddvq_f32(ay);gz=vaddvq_f32(az);
                fx[row]=pt[0];
            }else{
            #pragma clang loop vectorize(enable) interleave_count(4)
            for(int col=0;col<size;col++){
                double dx=xx[col]-pt[0],dy=yy[col]-pt[1],dz=zz[col]-pt[2];
                double inv=1/std::sqrt(dx*dx+dy*dy+dz*dz), cube=inv*inv*inv;
                sum+=inv; gx+=dx*cube; gy+=dy*cube; gz+=dz*cube;
            }
            }
            xx[row]=pt[0];
            for(int col=size-extra;col<size;col++){
                double dx=xx[col]-pt[0],dy=yy[col]-pt[1],dz=zz[col]-pt[2];
                sum+=1/std::sqrt(dx*dx+dy*dy+dz*dz);
            }
            energy+=sum-1e-10;
            double radial=gx*pt[0]+gy*pt[1]+gz*pt[2];
            grad[3*row]=gx-radial*pt[0]; grad[3*row+1]=gy-radial*pt[1]; grad[3*row+2]=gz-radial*pt[2];
        }
        return energy*.5;
    };
    constexpr int memory=10;
    Vec moves[memory], changes[memory];
    double rho[memory],alpha[memory],energy=evaluate();
    int history=0;
    double spacing=std::sqrt(14.51/size), initial=.18*spacing*spacing*spacing;
    for(int iter=0;iter<steps && dot(grad,grad)>count*tolerance*tolerance;iter++){
        direction=grad;
        for(int past=history-1;past>=std::max(0,history-memory);past--){
            int slot=past%memory;
            alpha[slot]=dot(moves[slot],direction)*rho[slot];
            for(int pos=0;pos<dim;pos++) direction[pos]-=alpha[slot]*changes[slot][pos];
        }
        double scale=initial;
        if(history){int slot=(history-1)%memory;scale=1/(rho[slot]*dot(changes[slot],changes[slot]));}
        for(double& val:direction) val*=scale;
        for(int past=std::max(0,history-memory);past<history;past++){
            int slot=past%memory;
            double coeff=alpha[slot]-rho[slot]*dot(changes[slot],direction);
            for(int pos=0;pos<dim;pos++) direction[pos]+=coeff*moves[slot][pos];
        }
        previous=points; oldgrad=grad;
        double slope=dot(grad,direction), largest=0;
        for(double val:direction) largest=std::max(largest,std::abs(val));
        double step=std::min(1.,.25*spacing/largest), trial;
        do {
            for(int pos=0;pos<dim;pos++) points[pos]=previous[pos]-step*direction[pos];
            trial=evaluate();
            if(fast ? dot(grad,direction)>-1.8*slope : trial<=energy-1e-4*step*slope+2e-15*energy) break;
            step*=.5;
        } while(step>1e-12);
        energy=trial;
        int slot=history%memory;
        moves[slot].resize(dim);changes[slot].resize(dim);
        for(int pos=0;pos<dim;pos++){
            moves[slot][pos]=points[pos]-previous[pos]; changes[slot][pos]=grad[pos]-oldgrad[pos];
        }
        double curvature=dot(moves[slot],changes[slot]);
        if(curvature>0){rho[slot]=1/curvature;history++;}else history=0;
    }
    if(fast){fast=false;energy=evaluate();}
    std::copy(points.begin(),points.end(),data);
    return energy*order+constant;
}
