// mnfe.c - 2D axisymmetric explicit FE: rigid microneedle insertion into 3-layer skin
// SC (lin. elastic, erosion: max principal / max shear), dermis (1st-order Ogden, ANSYS convention
// W=(mu/alpha)*sum(lb^alpha-3)+(1/d)(J-1)^2, erosion: max principal), hypodermis (lin. elastic)
// element erosion with retained nodal inertia, Coulomb friction, rigid needle, kinematic contact.
// units SI. per-radian quantities internally, x2pi on output.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define PI 3.14159265358979323846

typedef struct {
  double H,W,D; int tipflat;
  double V,depth_end,dt,cfl,mu_f,ehg;
  double E_sc,nu_sc,rho_sc,sig_t_sc,tau_sc;
  double mu1,alpha1,D1,rho_d,sig_t_d;
  double E_h,nu_h,rho_h;
  double eps_geo,t_sc,t_d,t_h,R_dom,h0r,g1,h0d,cd;
  int ref,test,noerode,rec,dbg,nofreeze,fullbox,noshear,nojau;
  char out[256];
} Cfg;
static Cfg C;

static void defaults(void){
  C.H=387e-6;C.W=545e-6;C.D=28e-6;C.tipflat=0;
  C.V=1.0;C.depth_end=200e-6;C.dt=1e-9;C.cfl=0.6;C.mu_f=0.42;C.ehg=0.05;
  C.E_sc=224.69e6;C.nu_sc=0.49;C.rho_sc=1300;C.sig_t_sc=20e6;C.tau_sc=11.5e6;
  C.mu1=0.0568e6;C.alpha1=13.3;C.D1=0.0745e-6;C.rho_d=1200;C.sig_t_d=7e6;
  C.E_h=0.1e6;C.nu_h=0.48;C.rho_h=971;
  C.eps_geo=1.5;C.t_sc=14.25e-6;C.t_d=2e-3;C.t_h=1.1e-3;C.R_dom=1.5e-3;
  C.h0r=1.2e-6;C.g1=1.02;C.h0d=1.6e-6;C.cd=300;
  C.dbg=0;C.nofreeze=0;C.fullbox=0;C.noshear=0;C.nojau=0;C.ref=1;C.test=0;C.noerode=0;C.rec=20;strcpy(C.out,"run");
}

static double th_,st_,ct_,tn_,R_,r0_,ht_;
static double rn_of_h(double h){
  if(C.tipflat) return r0_+h*tn_;
  if(h<=ht_){ double a=R_-h; double q=R_*R_-a*a; return q>0?sqrt(q):0; }
  return R_*ct_+(h-ht_)*tn_;
}
// signed gap (>0 outside) and outward normal of needle surface; point (r,h), h measured from tip
static inline void needle_gap(double r,double h,double*gap,double*nr,double*nz,int*tipzone){
  if(C.tipflat){
    double g1=-h, g2=(r-r0_-h*tn_)*ct_;
    if(g1>g2){*gap=g1;*nr=0;*nz=-1;*tipzone=1;} else {*gap=g2;*nr=ct_;*nz=-st_;*tipzone=0;}
  } else {
    double pr=r, ph=h-R_;
    if(pr*st_+ph*ct_<=0){
      double d=sqrt(pr*pr+ph*ph); *gap=d-R_;
      if(d>1e-30){*nr=pr/d;*nz=ph/d;} else {*nr=0;*nz=-1;}
      *tipzone=1;
    } else { *gap=(r-R_*ct_)*ct_+(h-(R_-R_*st_))*(-st_); *nr=ct_;*nz=-st_;*tipzone=0; }
  }
}

static int graded(double L,double h0,double g,double*h){
  int n,i;
  if(g<=1.0000001){ n=(int)floor(L/h0+0.5); if(n<1)n=1; for(i=0;i<n;i++)h[i]=L/n; return n; }
  n=(int)ceil(log(1.0+L*(g-1.0)/h0)/log(g)); if(n<1)n=1;
  double s=0; for(i=0;i<n;i++){h[i]=h0*pow(g,i); s+=h[i];}
  double f=L/s; for(i=0;i<n;i++)h[i]*=f;
  return n;
}

int main(int argc,char**argv){
  defaults();
  for(int a=1;a<argc;a++){
    char*eq=strchr(argv[a],'='); if(!eq)continue; *eq=0; const char*k=argv[a]; const char*v=eq+1; double d=atof(v);
    if(!strcmp(k,"H"))C.H=d*1e-6; else if(!strcmp(k,"W"))C.W=d*1e-6; else if(!strcmp(k,"D"))C.D=d*1e-6;
    else if(!strcmp(k,"tipflat"))C.tipflat=(int)d; else if(!strcmp(k,"V"))C.V=d;
    else if(!strcmp(k,"depth"))C.depth_end=d*1e-6; else if(!strcmp(k,"dt"))C.dt=d;
    else if(!strcmp(k,"cfl"))C.cfl=d; else if(!strcmp(k,"mu"))C.mu_f=d; else if(!strcmp(k,"ehg"))C.ehg=d;
    else if(!strcmp(k,"ref"))C.ref=(int)d; else if(!strcmp(k,"test"))C.test=(int)d;
    else if(!strcmp(k,"noerode"))C.noerode=(int)d; else if(!strcmp(k,"rec"))C.rec=(int)d;
    else if(!strcmp(k,"out"))strncpy(C.out,v,255);
    else if(!strcmp(k,"epsgeo"))C.eps_geo=d; else if(!strcmp(k,"tsc"))C.t_sc=d*1e-6;
    else if(!strcmp(k,"Esc"))C.E_sc=d*1e6; else if(!strcmp(k,"sigsc"))C.sig_t_sc=d*1e6;
    else if(!strcmp(k,"tausc"))C.tau_sc=d*1e6; else if(!strcmp(k,"sigd"))C.sig_t_d=d*1e6;
    else if(!strcmp(k,"mu1"))C.mu1=d*1e6; else if(!strcmp(k,"alpha1"))C.alpha1=d;
    else if(!strcmp(k,"g1"))C.g1=d; else if(!strcmp(k,"dbg"))C.dbg=(int)d; else if(!strcmp(k,"nofreeze"))C.nofreeze=(int)d; else if(!strcmp(k,"fullbox"))C.fullbox=(int)d; else if(!strcmp(k,"noshear"))C.noshear=(int)d; else if(!strcmp(k,"nojau"))C.nojau=(int)d; else fprintf(stderr,"unknown arg %s\n",k);
  }
  if(C.test){C.noerode=1;C.mu_f=0;}
  // needle
  R_=C.D/2; r0_=C.D/2; th_=atan((C.W-C.D)/(2*C.H)); st_=sin(th_); ct_=cos(th_); tn_=tan(th_); ht_=R_-R_*st_;
  double rf=rn_of_h(C.depth_end+15e-6)+40e-6; if(rf>0.5*C.R_dom)rf=0.5*C.R_dom;
  int ref=C.ref;
  // ---------- mesh ----------
  double *hr=malloc(4000*sizeof(double)),*hz=malloc(4000*sizeof(double));
  double tmp[4000];
  int n1=graded(rf,C.h0r/ref,C.g1,tmp); memcpy(hr,tmp,n1*sizeof(double));
  int n2=graded(C.R_dom-rf,hr[n1-1]*1.05,1.08,tmp); memcpy(hr+n1,tmp,n2*sizeof(double));
  int NC=n1+n2, NI=NC+1;
  int nsc=12*ref; int row=0;
  for(int i=0;i<nsc;i++)hz[row++]=C.t_sc/nsc;
  double dfine=C.depth_end+150e-6;
  int nd1=graded(dfine,C.h0d/ref,1.03,tmp); memcpy(hz+row,tmp,nd1*sizeof(double)); row+=nd1;
  int nd2=graded(C.t_d-dfine,hz[row-1]*1.05,1.08,tmp); memcpy(hz+row,tmp,nd2*sizeof(double)); row+=nd2;
  int nh=graded(C.t_h,hz[row-1]*1.1,1.12,tmp); memcpy(hz+row,tmp,nh*sizeof(double)); row+=nh;
  int NR=row, NJ=NR+1;
  int NN=NI*NJ, NE=NC*NR;
  unsigned char*matrow=malloc(NR);
  for(int j=0;j<NR;j++) matrow[j]= (j<nsc)?0:(j<nsc+nd1+nd2?1:2);
  if(C.test)for(int j=0;j<NR;j++)matrow[j]=(unsigned char)(C.test-1);
  double*X0=malloc(NN*sizeof(double)),*x=malloc(NN*sizeof(double)),*z=malloc(NN*sizeof(double));
  double*vx=calloc(NN,sizeof(double)),*vz=calloc(NN,sizeof(double)),*m=calloc(NN,sizeof(double));
  double*fx=calloc(NN,sizeof(double)),*fz=calloc(NN,sizeof(double));
  double rr=0; double*rcoord=malloc(NI*sizeof(double)); rcoord[0]=0; for(int i=0;i<NC;i++){rr+=hr[i];rcoord[i+1]=rr;}
  double dd=0; double*zdepth=malloc(NJ*sizeof(double)); zdepth[0]=0; for(int j=0;j<NR;j++){dd+=hz[j];zdepth[j+1]=dd;}
  for(int j=0;j<NJ;j++)for(int i=0;i<NI;i++){int n=j*NI+i;x[n]=rcoord[i];z[n]=-zdepth[j];X0[n]=x[n];}
  // element data
  double *sxx=calloc(NE,8),*szz=calloc(NE,8),*sxz=calloc(NE,8),*sth=calloc(NE,8),*eint=calloc(NE,8);
  double *Ue=calloc(NE,8),*disc=calloc(NE,8),*Qr=calloc(NE,8),*Qz=calloc(NE,8),*A0=malloc(NE*8),*rc0=malloc(NE*8),*Ve0=malloc(NE*8);
  double *b0x=malloc(NE*4*8),*b0y=malloc(NE*4*8);
  unsigned char*alive=malloc(NE); memset(alive,1,NE);
  double lam_sc=C.E_sc*C.nu_sc/((1+C.nu_sc)*(1-2*C.nu_sc)), mu_sc=C.E_sc/(2*(1+C.nu_sc));
  double lam_h=C.E_h*C.nu_h/((1+C.nu_h)*(1-2*C.nu_h)), mu_h=C.E_h/(2*(1+C.nu_h));
  double K_d=2.0/C.D1, G_d=0.5*C.mu1*C.alpha1;
  double cdm=sqrt((K_d+4.0/3.0*3.0*G_d*0+ 4.0/3.0*G_d)/C.rho_d); (void)cdm;
  double madd=0, mtot=0, smax=1;
  for(int j=0;j<NR;j++)for(int i=0;i<NC;i++){
    int e=j*NC+i; int nUL=j*NI+i,nUR=nUL+1,nLL=nUL+NI,nLR=nLL+1;
    double xs[4]={x[nLL],x[nLR],x[nUR],x[nUL]}, ys[4]={z[nLL],z[nLR],z[nUR],z[nUL]};
    double A=0.5*((xs[0]-xs[2])*(ys[1]-ys[3])+(xs[3]-xs[1])*(ys[0]-ys[2]));
    double iA2=1.0/(2*A);
    double bx[4]={(ys[1]-ys[3])*iA2,(ys[2]-ys[0])*iA2,(ys[3]-ys[1])*iA2,(ys[0]-ys[2])*iA2};
    double by[4]={(xs[3]-xs[1])*iA2,(xs[0]-xs[2])*iA2,(xs[1]-xs[3])*iA2,(xs[2]-xs[0])*iA2};
    for(int k=0;k<4;k++){b0x[e*4+k]=bx[k];b0y[e*4+k]=by[k];}
    double rc=0.25*(xs[0]+xs[1]+xs[2]+xs[3]);
    A0[e]=A; rc0[e]=rc; Ve0[e]=A*rc;
    int mt=matrow[j]; double rho=mt==0?C.rho_sc:(mt==1?C.rho_d:C.rho_h);
    double c = mt==0? sqrt((lam_sc+2*mu_sc)/rho) : (mt==1? C.cd : sqrt((lam_h+2*mu_h)/rho));
    double d1=hypot(xs[0]-xs[2],ys[0]-ys[2]), d2=hypot(xs[1]-xs[3],ys[1]-ys[3]);
    double Lc=A/(d1>d2?d1:d2);
    double dte=Lc/c; double s=1.0; double need=C.dt/C.cfl;
    if(dte<need){ s=(need/dte)*(need/dte); }
    if(s>smax)smax=s;
    double me=rho*s*Ve0[e]/4.0, m0=rho*Ve0[e]/4.0;
    nUL=nUL; m[nLL]+=me;m[nLR]+=me;m[nUR]+=me;m[nUL]+=me; mtot+=4*m0; madd+=4*(me-m0);
  }
  unsigned char*fixall=calloc(NN,1),*axis=calloc(NN,1),*ndead=calloc(NN,1);
  for(int j=0;j<NJ;j++){axis[j*NI]=1; fixall[j*NI+NI-1]=1;}
  for(int i=0;i<NI;i++)fixall[(NJ-1)*NI+i]=1;
  // contact box
  int ic=0; while(ic<NI-1 && rcoord[ic]<rf)ic++;
  fprintf(stderr,"mesh NC=%d NR=%d NE=%d rf=%.1fum  max mass scale=%.2f added mass frac=%.3g  th=%.2fdeg\n",NC,NR,NE,rf*1e6,smax,madd/mtot,th_*180/PI);
  fprintf(stderr,"SC rows=%d dermis rows=%d (fine %d) hypo rows=%d\n",nsc,nd1+nd2,nd1,nh);
  // window for per-step dermis stress update
  int iwin=ic+5; if(iwin>NC)iwin=NC; int jwin=nsc+nd1;
  // ---------- run ----------
  double dt=C.dt; long nsteps=(long)ceil(C.depth_end/(C.V*dt));
  char fn[300]; snprintf(fn,300,"%s_hist.csv",C.out); FILE*fo=fopen(fn,"w");
  fprintf(fo,"depth_um,F_mN,Fn_mN,Ft_mN,Ftip_mN,Fcone_mN,KE_uJ,IE_uJ,Eer_uJ,Efric_uJ,Ehg_uJ,Wneedle_uJ,n_er,Ver_um3,hole_top_um,hole_sc_bot_um,zs_axis_um,zs_far_um\n");
  double Eer=0,Efric=0,Ehg=0,Wn=0,Ver=0; long ner=0; double sA=0,sC=0,sZ=0,sIE=0,sHG=0,sKEdelta=0,IEn=0,EerU=0; double IEprev=0,HGprev=0;
  double sF=0,sFn=0,sFt=0,sFtip=0,sFcone=0;
  double twopi=2*PI;
  for(long step=0;step<nsteps;step++){
    double t=step*dt;
    memset(fx,0,NN*sizeof(double)); memset(fz,0,NN*sizeof(double));
    int chkgeo=((step%10)==0);
    for(int j=0;j<NR;j++){
      int mt=matrow[j];
      for(int i=0;i<NC;i++){
        int e=j*NC+i; if(!alive[e])continue;
        int nUL=j*NI+i,nUR=nUL+1,nLL=nUL+NI,nLR=nLL+1;
        double x1=x[nLL],x2=x[nLR],x3=x[nUR],x4=x[nUL];
        double y1=z[nLL],y2=z[nLR],y3=z[nUR],y4=z[nUL];
        double A=0.5*((x1-x3)*(y2-y4)+(x4-x2)*(y1-y3));
        if(A<=0.02*A0[e] && !C.noerode){ goto erode; }
        {
        double iA2=1.0/(2*A);
        double bx[4]={(y2-y4)*iA2,(y3-y1)*iA2,(y4-y2)*iA2,(y1-y3)*iA2};
        double by[4]={(x4-x2)*iA2,(x1-x3)*iA2,(x2-x4)*iA2,(x3-x1)*iA2};
        double u1=vx[nLL],u2=vx[nLR],u3=vx[nUR],u4=vx[nUL];
        double w1=vz[nLL],w2=vz[nLR],w3=vz[nUR],w4=vz[nUL];
        double rc=0.25*(x1+x2+x3+x4); double rcA=rc*A;
        double Lrr=bx[0]*u1+bx[1]*u2+bx[2]*u3+bx[3]*u4;
        double Lrz=by[0]*u1+by[1]*u2+by[2]*u3+by[3]*u4;
        double Lzr=bx[0]*w1+bx[1]*w2+bx[2]*w3+bx[3]*w4;
        double Lzz=by[0]*w1+by[1]*w2+by[2]*w3+by[3]*w4;
        double Lth=0.25*(u1+u2+u3+u4)/rc;
        double Drz=0.5*(Lrz+Lzr);
        double Ge;
        if(mt!=1){
          double lam=mt==0?lam_sc:lam_h, mu=mt==0?mu_sc:mu_h; Ge=mu;
          double trD=Lrr+Lzz+Lth, wr=C.nojau?0.0:0.5*(Lrz-Lzr);
          double a=sxx[e],b=szz[e],c=sxz[e];
          sxx[e]=a+dt*(lam*trD+2*mu*Lrr+2*wr*c);
          szz[e]=b+dt*(lam*trD+2*mu*Lzz-2*wr*c);
          sxz[e]=c+dt*(2*mu*Drz+wr*(b-a));
          sth[e]=sth[e]+dt*(lam*trD+2*mu*Lth);
          { double pm=(sxx[e]+szz[e]+sth[e])/3.0, a1=sxx[e]-pm,a2=szz[e]-pm,a3=sth[e]-pm; double dd2=a1*a1+a2*a2+a3*a3+2*sxz[e]*sxz[e]; double Kb=lam+2.0*mu/3.0;
            Ue[e]=(dd2/(4*mu)+pm*pm/(2*Kb))*rcA; }
        } else {
          Ge=G_d;
          if(1){
            const double*B0x=&b0x[e*4],*B0y=&b0y[e*4];
            double Frr=x1*B0x[0]+x2*B0x[1]+x3*B0x[2]+x4*B0x[3];
            double Frz=x1*B0y[0]+x2*B0y[1]+x3*B0y[2]+x4*B0y[3];
            double Fzr=y1*B0x[0]+y2*B0x[1]+y3*B0x[2]+y4*B0x[3];
            double Fzz=y1*B0y[0]+y2*B0y[1]+y3*B0y[2]+y4*B0y[3];
            double Fth=rc/rc0[e];
            double B11=Frr*Frr+Frz*Frz,B22=Fzr*Fzr+Fzz*Fzz,B12=Frr*Fzr+Frz*Fzz;
            double mm=0.5*(B11+B22), q=0.5*(B11-B22), dq=sqrt(q*q+B12*B12);
            double e1=mm+dq,e2=mm-dq;
            if(e2<=1e-9||Fth<=1e-3){ if(!C.noerode) goto erode; }
            double L1=0.5*log(e1),L2=0.5*log(e2),L3=log(Fth),LJ=L1+L2+L3,J=exp(LJ);
            double p1=exp(C.alpha1*(L1-LJ/3)),p2=exp(C.alpha1*(L2-LJ/3)),p3=exp(C.alpha1*(L3-LJ/3));
            double S=(p1+p2+p3)/3.0, pr=2.0*(J-1.0)/C.D1, cst=C.mu1/J;
            double s1=cst*(p1-S)+pr,s2=cst*(p2-S)+pr,s3=cst*(p3-S)+pr;
            double c2=0.5,sc=0.0; if(dq>1e-14){c2=0.5*(1+q/dq);sc=B12/(2*dq);}
            Ue[e]=(C.mu1/C.alpha1*(p1+p2+p3-3.0)+(J-1.0)*(J-1.0)/C.D1)*Ve0[e];
            sxx[e]=s1*c2+s2*(1-c2); szz[e]=s1*(1-c2)+s2*c2; sxz[e]=(s1-s2)*sc; sth[e]=s3;
            // geometric strain (Hencky, deviatoric effective)
            if(chkgeo && !C.noerode){
              double em=LJ/3, a1=L1-em,a2=L2-em,a3=L3-em;
              double eq=sqrt(2.0/3.0*(a1*a1+a2*a2+a3*a3));
              if(eq>=C.eps_geo) goto erode;
            }
          }
        }
        // failure (stress based)
        if(!C.noerode && mt!=2 && 1){
          double sa=0.5*(sxx[e]+szz[e]), Rr=sqrt(0.25*(sxx[e]-szz[e])*(sxx[e]-szz[e])+sxz[e]*sxz[e]);
          double p1=sa+Rr,p2=sa-Rr,p3=sth[e];
          double pmax=p1>p3?p1:p3, pmin=p2<p3?p2:p3;
          if(mt==0){ if(pmax>=C.sig_t_sc || (!C.noshear && 0.5*(pmax-pmin)>=C.tau_sc)) goto erode; }
          else { if(pmax>=C.sig_t_d) goto erode; }
        }
        if(!C.noerode && mt==0 && chkgeo){
          // geometric strain for hypoelastic SC via F from geometry
          const double*B0x=&b0x[e*4],*B0y=&b0y[e*4];
          double Frr=x1*B0x[0]+x2*B0x[1]+x3*B0x[2]+x4*B0x[3];
          double Frz=x1*B0y[0]+x2*B0y[1]+x3*B0y[2]+x4*B0y[3];
          double Fzr=y1*B0x[0]+y2*B0x[1]+y3*B0x[2]+y4*B0x[3];
          double Fzz=y1*B0y[0]+y2*B0y[1]+y3*B0y[2]+y4*B0y[3];
          double Fth=rc/rc0[e];
          double B11=Frr*Frr+Frz*Frz,B22=Fzr*Fzr+Fzz*Fzz,B12=Frr*Fzr+Frz*Fzz;
          double mm=0.5*(B11+B22), q=0.5*(B11-B22), dq=sqrt(q*q+B12*B12);
          double e1=mm+dq,e2=mm-dq;
          if(e2<=1e-9||Fth<=1e-3) goto erode;
          double L1=0.5*log(e1),L2=0.5*log(e2),L3=log(Fth),em=(L1+L2+L3)/3;
          double a1=L1-em,a2=L2-em,a3=L3-em;
          if(sqrt(2.0/3.0*(a1*a1+a2*a2+a3*a3))>=C.eps_geo) goto erode;
        }
        // stress power
        eint[e]+=rcA*dt*(sxx[e]*Lrr+szz[e]*Lzz+2*sxz[e]*Drz+sth[e]*Lth);
        // nodal forces
        {
          double hoop=sth[e]*A*0.25;
          int nn[4]={nLL,nLR,nUR,nUL};
          double sr=sxx[e],sz=szz[e],srz=sxz[e];
          // hourglass
          double hx=x1-x2+x3-x4,hy=y1-y2+y3-y4;
          double hsg[4]={1,-1,1,-1}; double G[4];
          double sb2=0;
          for(int k=0;k<4;k++){G[k]=0.25*(hsg[k]-bx[k]*hx-by[k]*hy); sb2+=bx[k]*bx[k]+by[k]*by[k];}
          double qr=G[0]*u1+G[1]*u2+G[2]*u3+G[3]*u4, qz=G[0]*w1+G[1]*w2+G[2]*w3+G[3]*w4;
          double kap=C.ehg*Ge*rcA*sb2;
          Qr[e]+=kap*dt*qr; Qz[e]+=kap*dt*qz;
          Ehg+=(Qr[e]*qr+Qz[e]*qz)*dt;
          double pwf=0; double uu[4]={u1,u2,u3,u4},ww[4]={w1,w2,w3,w4};
          for(int k=0;k<4;k++){
            double dfx=-((sr*bx[k]+srz*by[k])*rcA+hoop+Qr[e]*G[k]);
            double dfz=-((srz*bx[k]+sz*by[k])*rcA+Qz[e]*G[k]);
            fx[nn[k]]+=dfx; fz[nn[k]]+=dfz; pwf+=dfx*uu[k]+dfz*ww[k];
          }
          if(C.dbg==6){ double pws=-(rcA*(sr*Lrr+srz*(Lrz+Lzr)+sz*Lzz)+sth[e]*A*0.25*(u1+u2+u3+u4)+Qr[e]*qr+Qz[e]*qz); disc[e]+=(pwf-pws)*dt; }
        }
        continue;
        }
      erode:
        alive[e]=0; sxx[e]=szz[e]=sxz[e]=sth[e]=0; Qr[e]=Qz[e]=0; EerU+=Ue[e]; Ue[e]=0; Eer+=eint[e]; eint[e]=0; ner++; Ver+=Ve0[e];
      }
    }
    double KE0=0; if(C.dbg==5){ for(int n=0;n<NN;n++)KE0+=0.5*m[n]*(vx[n]*vx[n]+vz[n]*vz[n]); }
    // ---- freeze fully detached nodes (all adjacent elements eroded) ----
    if((step%20)==0){
      for(int j=0;j<NJ;j++)for(int i=0;i<NI;i++){ int n=j*NI+i; if(ndead[n])continue; int al=0;
        for(int q=0;q<4;q++){int jj=j-(q/2),ii=i-(q%2); if(jj>=0&&ii>=0&&jj<NR&&ii<NC) al+=alive[jj*NC+ii];}
        if(al==0 && !C.nofreeze){ndead[n]=1;vx[n]=0;vz[n]=0;} }
    }
    // ---- node update ----
    for(int n=0;n<NN;n++){
      if(fixall[n]||ndead[n]){vx[n]=0;vz[n]=0;continue;}
      double vxo=vx[n],vzo=vz[n];
      vx[n]+=dt*fx[n]/m[n]; vz[n]+=dt*fz[n]/m[n];
      if(axis[n])vx[n]=0;
      IEn-=dt*(fx[n]*0.5*(vxo+vx[n])+fz[n]*0.5*(vzo+vz[n]));
    }
    double KE1=0; if(C.dbg==5){ for(int n=0;n<NN;n++)KE1+=0.5*m[n]*(vx[n]*vx[n]+vz[n]*vz[n]); }
    // ---- contact (needle tip position at end of step) ----
    double ztip=-C.V*(t+dt);
    double Fz=0,Fnz=0,Ftz=0,Ftip=0,Fcone=0;
    double depthnow=C.V*(t+dt);
    int jc=0; while(jc<NR && zdepth[jc]<=depthnow+25e-6)jc++; int icc=ic; if(C.fullbox){jc=NJ-1;icc=NI-1;}
    for(int j=0;j<=jc && j<NJ;j++)for(int i=0;i<=icc;i++){
      int n=j*NI+i; if(fixall[n]||ndead[n])continue;
      double rt=x[n]+dt*vx[n], zt=z[n]+dt*vz[n]; double h=zt-ztip;
      if(h<0||h>C.H)continue;
      double gap,nr,nz; int tz; needle_gap(rt,h,&gap,&nr,&nz,&tz);
      if(gap>=0)continue;
      double pen=-gap, dvn=pen/dt;
      if(C.dbg==2 && pen>0.1e-6){ static int cnt=0; if(cnt++<12){ int ee[4]={-1,-1,-1,-1}; int al=0; for(int q=0;q<4;q++){int jj=j-(q/2),ii=i-(q%2); if(jj>=0&&ii>=0&&jj<NR&&ii<NC) al+=alive[jj*NC+ii];}
        fprintf(stderr,"BIGPEN step %ld depth %.2f node(i=%d,j=%d) r=%.2f z=%.2f h=%.2f pen=%.3fum tipzone=%d alive_adj=%d vx=%.1f vz=%.1f m=%.3g\n",step,depthnow*1e6,i,j,rt*1e6,zt*1e6,h*1e6,pen*1e6,tz,al,vx[n],vz[n],m[n]); } }
      vx[n]+=dvn*nr; vz[n]+=dvn*nz;
      double tr=-nz, tzv=nr;
      double vrel=vx[n]*tr+(vz[n]+C.V)*tzv;
      double lim=C.mu_f*dvn, dvt=-vrel; if(dvt>lim)dvt=lim; if(dvt<-lim)dvt=-lim;
      vx[n]+=dvt*tr; vz[n]+=dvt*tzv; if(axis[n])vx[n]=0;
      double vrel_a=vrel+dvt;
      Efric+=0.5*m[n]*(vrel*vrel-vrel_a*vrel_a);
      double fn=-m[n]*dvn*nz/dt, ft=-m[n]*dvt*tzv/dt;
      Fnz+=fn; Ftz+=ft; Fz+=fn+ft; if(tz)Ftip+=fn+ft; else Fcone+=fn+ft;
    }
    double KE2=0; if(C.dbg==5){ for(int n=0;n<NN;n++)KE2+=0.5*m[n]*(vx[n]*vx[n]+vz[n]*vz[n]); sA+=KE1-KE0; sC+=KE2-KE1; }
    for(int n=0;n<NN;n++){ if(fixall[n]||ndead[n])continue; x[n]+=dt*vx[n]; z[n]+=dt*vz[n]; if(axis[n])x[n]=0; }
    Wn+=Fz*C.V*dt;
    sF+=Fz;sFn+=Fnz;sFt+=Ftz;sFtip+=Ftip;sFcone+=Fcone;
    if(((step+1)%C.rec)==0){
      double ke=0; for(int n=0;n<NN;n++)ke+=0.5*m[n]*(vx[n]*vx[n]+vz[n]*vz[n]);
      double ie=0; for(int e=0;e<NE;e++)ie+=Ue[e];
      // hole radii: contiguous eroded elements from axis in SC top row / SC bottom row
      int k0=0; while(k0<NC && !alive[0*NC+k0])k0++;
      int k1=0; while(k1<NC && !alive[(nsc-1)*NC+k1])k1++;
      double r=C.rec; double g=twopi/r;
      fprintf(fo,"%.5f,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%ld,%.6g,%.4f,%.4f,%.5f,%.5f\n",
        C.V*(t+dt)*1e6, g*sF*1e3, g*sFn*1e3, g*sFt*1e3, g*sFtip*1e3, g*sFcone*1e3,
        twopi*ke*1e6, twopi*ie*1e6, twopi*EerU*1e6, twopi*Efric*1e6, twopi*Ehg*1e6, twopi*Wn*1e6,
        ner, twopi*Ver*1e18, rcoord[k0]*1e6, rcoord[k1]*1e6, z[0]*1e6, z[ic]*1e6);
      if(C.dbg){ double vm=0; int nm=0; for(int n=0;n<NN;n++){double q=vx[n]*vx[n]+vz[n]*vz[n]; if(q>vm){vm=q;nm=n;}}
        double amin=1e9; int em=0; for(int e=0;e<NE;e++) if(alive[e]){ int jj=e/NC,ii=e%NC; int nUL=jj*NI+ii,nUR=nUL+1,nLL=nUL+NI,nLR=nLL+1;
          double A=0.5*((x[nLL]-x[nUR])*(z[nLR]-z[nUL])+(x[nUL]-x[nLR])*(z[nLL]-z[nUR])); double q=A/A0[e]; if(q<amin){amin=q;em=e;} }
        fprintf(stderr,"dbg depth %.3f vmax=%.2f at (i=%d,j=%d) minA/A0=%.3f at (i=%d,j=%d,mat=%d) F=%.4f\n",C.V*(t+dt)*1e6,sqrt(vm),nm%NI,nm/NI,amin,em%NC,em/NC,matrow[em/NC],g*sF*1e3); }
      if(C.dbg==3 && (((step+1)/C.rec)%100==0)){ double im[3]={0,0,0},imx[3]={0,0,0}; double mn[3]={1e30,1e30,1e30}; for(int e=0;e<NE;e++){int mm=matrow[e/NC]; im[mm]+=eint[e]; if(fabs(eint[e])>imx[mm]){imx[mm]=fabs(eint[e]);} if(eint[e]<mn[mm])mn[mm]=eint[e];}
        fprintf(stderr,"IEbyMat depth %.1f  SC=%.4g dermis=%.4g hypo=%.4g uJ | Wn=%.4g Eer=%.4g | min eint SC %.3g dermis %.3g\n",C.V*(t+dt)*1e6,twopi*im[0]*1e6,twopi*im[1]*1e6,twopi*im[2]*1e6,twopi*Wn*1e6,twopi*Eer*1e6,mn[0],mn[1]); }
      sF=sFn=sFt=sFtip=sFcone=0;
      if(C.dbg==5){ double ie2=0; for(int e=0;e<NE;e++)ie2+=eint[e]; double dIE=(ie2+Eer)-IEprev; IEprev=ie2+Eer; double dHG=Ehg-HGprev; HGprev=Ehg;
        sIE+=dIE; sHG+=dHG; { double ut=0; for(int e=0;e<NE;e++)ut+=Ue[e]; fprintf(stderr,"U_alive=%.4e EerU=%.4e Utot+EerU+KE+Efric+Ehg=%.4e ratio_to_Wn=%.2f\n",twopi*ut*1e6,twopi*EerU*1e6,twopi*(ut+EerU)*1e6+twopi*ke*1e6+twopi*Efric*1e6+twopi*Ehg*1e6,(twopi*(ut+EerU)*1e6+twopi*ke*1e6+twopi*Efric*1e6+twopi*Ehg*1e6)/(twopi*Wn*1e6)); } fprintf(stderr,"BAL depth %.2f  cum: dKE_force=%.4e dKE_contact=%.4e | IE+Eer=%.4e Ehg=%.4e Wn=%.4e Efric=%.3e | KE=%.3e\n",C.V*(t+dt)*1e6,twopi*sA*1e6,twopi*sC*1e6,twopi*(sIE)*1e6,twopi*Ehg*1e6,twopi*Wn*1e6,twopi*Efric*1e6,twopi*ke*1e6); }
      if(!isfinite(ke)){fprintf(stderr,"NaN at step %ld\n",step);break;}
      if(((step+1)/C.rec)%500==0)fprintf(stderr,"depth %.1f um  nEr=%ld\n",C.V*(t+dt)*1e6,ner);
    }
  }
  fclose(fo);
  if(C.dbg==6){ for(int r=0;r<6;r++){ int bi=0; double bv=0; for(int e=0;e<NE;e++) if(fabs(disc[e])>bv){bv=fabs(disc[e]);bi=e;} fprintf(stderr,"DISC e=(i=%d,j=%d,mat=%d alive=%d) disc=%.3e uJ eint=%.3e\n",bi%NC,bi/NC,matrow[bi/NC],alive[bi],twopi*disc[bi]*1e6,twopi*eint[bi]*1e6); disc[bi]=0; } double tt=0; for(int e=0;e<NE;e++)tt+=disc[e]; fprintf(stderr,"DISC rest sum %.3e uJ\n",twopi*tt*1e6);}
  if(C.dbg==4){ snprintf(fn,300,"%s_el.csv",C.out); FILE*fe=fopen(fn,"w"); fprintf(fe,"i,j,mat,alive,eint_uJ,sxx,szz,sxz,sth,r_um,z_um\n");
    for(int j=0;j<NR&&j<60;j++)for(int i=0;i<NC&&i<80;i++){int e=j*NC+i; int nUL=j*NI+i; fprintf(fe,"%d,%d,%d,%d,%.5g,%.4g,%.4g,%.4g,%.4g,%.3f,%.3f\n",i,j,matrow[j],alive[e],twopi*eint[e]*1e6,sxx[e],szz[e],sxz[e],sth[e],x[nUL]*1e6,z[nUL]*1e6);} fclose(fe);} 
  // final eroded map (row-wise hole radius)
  snprintf(fn,300,"%s_hole.csv",C.out); fo=fopen(fn,"w"); fprintf(fo,"depth_um,hole_r_um\n");
  for(int j=0;j<NR && zdepth[j]<400e-6;j++){ int k=0; while(k<NC&&!alive[j*NC+k])k++; fprintf(fo,"%.3f,%.3f\n",zdepth[j]*1e6,rcoord[k]*1e6);}
  fclose(fo);
  return 0;
}
