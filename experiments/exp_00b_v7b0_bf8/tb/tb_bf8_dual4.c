#include "../src/bf8_dual4.h"
#include <math.h>
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
static uint32_t rng=0x932741abU;
static uint32_t next(void){rng^=rng<<13; rng^=rng>>17; rng^=rng<<5; return rng;}
static const int wr[8]={16384,11585,0,-11585,-16384,-11585,0,11585};
static const int wi[8]={0,-11585,-16384,-11585,0,11585,16384,11585};
/* Independent direct DFT4, then generic complex rotation for FFT8. */
static void ref4(const int32_t *r,const int32_t *i,int stride,int64_t *R,int64_t *I){
    for(int k=0;k<4;k++) {R[k]=I[k]=0; for(int n=0;n<4;n++){
        int w=(2*k*n)&7;
        R[k]+=((int64_t)r[n*stride]*wr[w]-(int64_t)i[n*stride]*wi[w])/16384;
        I[k]+=((int64_t)r[n*stride]*wi[w]+(int64_t)i[n*stride]*wr[w])/16384;
    }}
}
int main(void){double maxerr[2]={0,0}; unsigned count=0;
    for(int trial=0;trial<10006;trial++){
        int32_t r[8],i[8],R[8],I[8];
        for(int n=0;n<8;n++){
            unsigned bits=trial<5006?16:24; uint32_t mask=(1u<<bits)-1;
            r[n]=(int32_t)(next()&mask)-(1<<(bits-1)); i[n]=(int32_t)(next()&mask)-(1<<(bits-1));
            if(trial==0){r[n]=i[n]=0;} if(trial==1){r[n]=n==0?1:0;i[n]=0;}
            if(trial==2){r[n]=8388607;i[n]=8388607;} if(trial==3){r[n]=-8388608;i[n]=-8388608;}
            if(trial==4){r[n]=(n&1)?8388607:-8388608;i[n]=-r[n]-1;}
            if(trial==5){r[n]=n;i[n]=-n;}
        }
        for(unsigned mode=0;mode<2;mode++){
            int64_t er[4],ei[4],orr[4],oi[4],rr[8],ri[8];
            ref4(r,i,mode?1:2,er,ei); ref4(r+(mode?4:1),i+(mode?4:1),mode?1:2,orr,oi);
            for(int k=0;k<4;k++){
                int64_t tr=(orr[k]*wr[k]-oi[k]*wi[k])/16384, ti=(orr[k]*wi[k]+oi[k]*wr[k])/16384;
                rr[k]=mode?er[k]:er[k]+tr; ri[k]=mode?ei[k]:ei[k]+ti;
                rr[k+4]=mode?orr[k]:er[k]-tr; ri[k+4]=mode?oi[k]:ei[k]-ti;
            }
            bf8_dual4(r,i,(uint8_t)mode,R,I);
            for(int k=0;k<8;k++){
                if(R[k]!=rr[k]||I[k]!=ri[k]){fprintf(stderr,"FAIL trial=%d mode=%u k=%d\n",trial,mode,k);return 1;}
                double ar=0,ai=0; int N=mode?4:8, base=mode?(k/4)*4:0;
                for(int n=0;n<N;n++){double a=-6.2831853071795864769*(k%N)*n/N;ar+=r[base+n]*cos(a)-i[base+n]*sin(a);ai+=r[base+n]*sin(a)+i[base+n]*cos(a);}
                if(trial>=6 && trial<5006){double err=hypot(R[k]-ar,I[k]-ai); if(err>maxerr[mode])maxerr[mode]=err;}
            }count++;
        }
    }
    printf("PASS: %u mode executions; exact integer reference.\n",count);
    printf("Max complex absolute error vs double DFT (16-bit random only): R8 %.6f, dual R4 %.6f\n",maxerr[0],maxerr[1]);return 0;
}
