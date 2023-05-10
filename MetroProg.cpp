#include <iostream>
#include <string>
#include <fstream>
#include <stdlib.h>
#include <cmath>

double const kB=1.38064852e-23;//Boltzmann constant
double const A=1e-10; //Angstrom
double const R=8.314462618;
long m = 2147483647, ab = 16807;
void confiniziale(int N,double l, double m, double T,double** r,double** v,double &ultval,long &ultvali,char s);
double maxwell_boltzmann(double m,double T,double v);
void drand(double &ultval,long &ultvali);
double calcpressione(double m, int n,double v,double** v0);
bool dist(double **r1, int i, int j);
void rivel(double **r1,double **v0,double **v1,int i,int j);
void correction(double **r1, double **v0,int i,int j,double r);

int main(int argc, const char * argv[])
{
  long ultvali;
  double ultval;
  std::cout<<time(NULL)<<std::endl;
    double  V, rho, l;//densità, lato cella di simulazione, parametri LJ

    double const A=1e-10; //Angstrom
    double m=39.948*1.6747e-27;//mass atomo argon
    int timesteps;
    int N;//numero di atomi
    long int Ntr;//numero time steps di rilassamento
    long int Nt;//numero time steps di simualazione
    double *r0mat,*r1mat,*v0mat,*v1mat,*f0mat,*f1mat,*rD0mat,*press;
    bool *cmat;
    bool **c;
    double **r0,**r1,**v0,**v1,**f0,**f1,**rD0;//array bidimensionali posizioni e velocità
    double T;//temperatura
    double ratetemp=1e-13;
    double vmax;//massimo spostamento lungo una direzione Cartesiana

    std::string namexyz;
    std::ofstream fxyz,flast,fene,fpress,fresoc,ftemp,fran,fmediam;
char t,sc;
    std::cout << "Vuoi mettere manualmente il seed? (s/n): \n";
    std::cin >> t;
    if(t=='s')
    {
      std::cout << "seed: \n";
      std::cin >> ultvali;

    }
    else if(t=='n')
    {
      ultvali=time(NULL);
    }
    else
    {
      std::cout<<"Errore di input"<<std::endl;
    }
    std::cout << "Numero di atomi: \n";
    std::cin >> N;
    std::cout << "Densità: (Kg/m^3) \n";
    std::cin >> rho;
    std::cout << "Tempertura (K): \n";
    std::cin >> T;
    std::cout << "Genera distribuzione di Maxwell-Boltzmann? (s/n): \n";
    std::cin >> sc;
    std::cout << "Spostamento massimo vel rigide (vmax): \n";
    std::cin >> vmax;
    std::cout << "Numero di passi rilassamento: \n";
    std::cin >> Ntr;
    std::cout << "Numero di passi simulazione: \n";
    std::cin >> Nt;
    std::cout << "Timesteps: \n";
    std::cin >> timesteps;

    V=(((double) N)*m/rho);
    double p=(N)*(kB)*T*(1/V);
    std::cout<<"Pressione Nominale (legge dei gas):  "<<p<<std::endl;
    double vavg,vrms,vprob,pavg,prms,pprob;
    vprob=sqrt((2*T*kB)/m);
    pprob=pow(vprob,2.)*(1./3.)*(1./V)*m*N;
    vavg=sqrt((8*T*kB)/(m*3.141592653589793));
    pavg=pow(vavg,2.)*(1./3.)*(1./V)*m*N;
    vrms=sqrt((3*T*kB)/m);
    prms=pow(vrms,2.)*(1./3.)*(1./V)*m*N;
    std::cout<<std::endl<<"Stime distribuzione Maxwell-Boltzmann"<<std::endl;
    std::cout<<"Velocità più probabile(m/s): "<<vprob<<"\n";
    std::cout<<"Velocità media(m/s): "<<vavg<<"\n";
    std::cout<<"Velrms(m/s): "<<vrms<<"  Prms: "<<prms<<"\n";


    //trova lato scatola di simulazione
    l=pow(V,1./3.);

    std::cout << "Lato cella Simulazione (Angstrom): " << l/(1e-10) << '\n';
    //alloca
    r0mat= new double[N*3];
    r1mat= new double[N*3];
    v0mat= new double[N*3];
    v1mat= new double[N*3];
    f0mat= new double[N*3];
    f1mat= new double[N*3];
    rD0mat= new double[N*3];
    cmat=new bool[N*N];
    press= new double[Ntr+Nt];
    c=new bool*[N];
    r0= new double*[N];
    r1= new double*[N];
    v0= new double*[N];
    v1= new double*[N];
    f0= new double*[N];
    f1= new double*[N];
    rD0= new double*[N];
    for (int i=0; i<N; i++) {
        r0[i]=&r0mat[i*3];
        r1[i]=&r1mat[i*3];
        v0[i]=&v0mat[i*3];
        v1[i]=&v1mat[i*3];
        f0[i]=&f0mat[i*3];
        f1[i]=&f1mat[i*3];
        rD0[i]=&rD0mat[i*3];
        c[i]=&cmat[i*N];
    }

    double te;
    double ekine;
    double pressione;
    fresoc.open("resoc.txt",std::ios::out);
    //starting coordinartes
    std::cout << "Genera configurazione di partenza:"<<std::endl;
    confiniziale( N, l,  m,  T,  r0, v0,ultval,ultvali,sc);
    pressione=calcpressione(m,N,V,v0);
    ekine=pressione*3*V*0.5;
      te=ekine*(2./kB)*(1./(3.*N-3.));
  std::cout<<"Pressione iniziale(Pa): "<<pressione<<std::endl;
  std::cout<<"Temperatura iniziale(K): "<<te<<std::endl;
  std::cout<<"Energia iniziale(J): "<<ekine<<std::endl;
    int count=0;
    double rate;
double di=71e-12+1e-14;
double da,ds,dene;
int ia;

double mediaP=0,mediaE=0,mediaT=0;
double mediaP2=0,mediaE2=0,mediaT2=0;
double errP,errT,errE;
ultvali=time(NULL);

  //Monte Carlo SF pos+vel
  fene.open("energiaSR.txt",std::ios::out);
  fpress.open("pressioneSR.txt",std::ios::out);
  ftemp.open("temperaturaSR.txt",std::ios::out);
  fran.open("RandomCheck.txt",std::ios::out);
  fmediam.open("Mediaevery.txt",std::ios::out);
  count=0;
  double contr1,contr2;
  double diffkin;
double counterp=0,counterE=0,counterT=0;
  bool g=true;
    for (int it=0; it < Ntr+Nt; it++) { //ciclo è per numero di step di rilassamento più quelli di Simulazione
        //scelgo atomo da spostare
        if(it%100000==0) {std::cout<<it<<std::endl;}
        if(it%50000==0) {
          if(it==0){ fmediam<<it<<"  "<<pressione<<"  "<<ekine<<"  "<<te<<"  "<<std::endl;}
          else{ fmediam<<it<<"  "<<(counterp)/50000<<"  "<<(counterE)/50000<<"  "<<(counterT)/50000<<"  "<<std::endl; counterp=0,counterE=0,counterT=0;}}
        drand(ultval,ultvali);
        if(g==true) {fran<<ultval<<"  "; g=false;}
        else {fran<<ultval<<"\n"<<ultval<<"  "; }
        da=ultval;
        da*=N; //da=da*N
        ia=floor(da);
        //std::cout << "Sposto l'atomo " << ia << '\n';

        //sposto random stando attento a PBC
        for(int i=0;i<N;i++){ //sposto vettore r0 in r1
            for(int k=0;k<3;k++){
             v1[i][k]=v0[i][k];
            }
        }
        contr1=0;
        contr2=0;

        for(int k=0;k<3;k++){
             contr1+=pow(v1[ia][k],2.);
             drand(ultval,ultvali);
             if(g==true) {fran<<ultval<<"  "; g=false;}
             else {fran<<ultval<<"\n"<<ultval<<"  ";}
             v1[ia][k]+=2.*vmax*(ultval-0.5);
             contr2+=pow(v1[ia][k],2.);
        }
        contr1=exp(-(0.5*m*contr1)/(kB*T));
contr2=exp(-(0.5*m*contr2)/(kB*T));
if(contr2>contr1)
{
  for(int i=0;i<N;i++){ //è passo 4
      for(int k=0;k<3;k++){
           v0[i][k]=v1[i][k];
      }
  }
  if(it>Ntr) count++;
}
else{
  drand(ultval,ultvali);
  if(g==true) {fran<<ultval<<"  "; g=false;}
  else {fran<<ultval<<"\n"<<ultval<<"  ";}
  if(ultval<(contr2/contr1))
  {
    for(int i=0;i<N;i++){ //è passo 4
        for(int k=0;k<3;k++){
             v0[i][k]=v1[i][k];
        }
    }
    if(it>Ntr) count++;
  }
}

pressione=calcpressione(m,N,V,v0);
fpress<<it<<"  "<<pressione<< '\n';
  ekine=pressione*3*V*0.5;
  te=ekine*(2./kB)*(1./(3.*N-3.));
  fene << it << "  " << ekine << '\n';
    ftemp<<it<<"  "<<te<< '\n';
    counterp+=pressione;
    counterE+=ekine;
    counterT+=te;
if(it>Ntr){
  mediaP+=pressione;
  mediaP2+=pow(pressione,2.);
  mediaE+=ekine;
  mediaE2+=pow(ekine,2.);
  mediaT+=te;
  mediaT2+=pow(te,2.);
      }

}

    rate=((double) count)/(((double) Nt));

   std::cout<<"RateSF: "<<rate<<"\n";
   fene.close();
   fpress.close();
   ftemp.close();
   fran.close();
   fmediam.close();
mediaP/=Nt;
mediaT/=Nt;
mediaE/=Nt;
mediaP2/=Nt;
mediaT2/=Nt;
mediaE2/=Nt;
errP=sqrt((mediaP2-pow(mediaP,2.))*(1./Nt));
errE=sqrt((mediaE2-pow(mediaE,2.))*(1./Nt));
errT=sqrt((mediaT2-pow(mediaT,2.))*(1./Nt));
std::cout<<"Pressione media(Pa):  "<<mediaP<<" +- "<<errP<<std::endl;
std::cout<<"Temperatura media(K):  "<<mediaT<<" +- "<<errT<<std::endl;
std::cout<<"Energia cinetica media(J):  "<<mediaE<<" +- "<<errE<<std::endl;
double qb;
if(mediaP<p) qb=mediaP/p;
else qb=p/mediaP;
std::cout<<"Aderenza a legge dei gas: "<<qb<<std::endl;

   std::ofstream fevt[N];
   //Ev temporale
   fpress.open("pressioneSRevT.txt",std::ios::out);
   std::string n;
   for(int i=0; i<N; i++)
   {
     n="evoltemp"+ std::__cxx11::to_string(i+1)+".txt";
     fevt[i].open(n,std::ios::out);
   }
   double prov=0,prov2=0,provt=0;
   for (int it=0; it < timesteps; it++) { //ciclo è per numero di step di rilassamento più quelli di Simulazione
   //if(it%1000==0)
  //  std::cout<<"Ite: "<<it<<"\n";

     fpress<<it<<"  "<<calcpressione(m,N,V,v0)<<"\n";
      for(int i=0; i<N; i++) //azzero matrice di controllo
      {
         for(int j=0; j<N; j++)
         {
             c[i][j]=false;
         }
      }

       //sposto stando attento a PBC
       for(int i=0;i<N;i++){ //sposto vettore r0 in r1
           for(int k=0;k<3;k++){
            r1[i][k]=r0[i][k]+v0[i][k]*ratetemp;
            v1[i][k]=v0[i][k];
           }
           for(int k=0;k<3;k++){ //se una part. oltrepassa l ricompare in 0 e viceversa
              if(r1[i][k]>(l-di)){
                  r1[i][k] -= (l-2*di);
              }else if(r1[i][k] < (0.+di)){
                  r1[i][k]+=(l-2*di);
              }
          }
       }



       for(int i=0; i<N; i++)
       {

         for(int j=0; j<N; j++){
           if(j!=i)
           {
             c[i][j]=dist(r1,i,j);

             if((c[j][i]==false)&&(c[i][j]==true))
             {
               prov=0,prov2=0;
               for(int k=0; k<3; k++)
               {
                  prov+=pow(v0[i][k],2.);
                  prov2+=pow(v0[j][k],2.);
               }
               prov=sqrt(prov);
               prov2=sqrt(prov2);
               provt=sqrt(prov2*prov2+prov*prov);
               fresoc<<it<<"  "<<i+1<<"  "<<j+1<<"  "<<prov<<"  "<<prov2<<"  "<<provt<<" | ";
               correction(r1,v1,i,j,ratetemp);
               rivel(r1,v0,v1,i,j);
               prov=0,prov2=0;
               for(int k=0; k<3; k++)
               {
                  prov+=pow(v0[i][k],2.);
                  prov2+=pow(v0[j][k],2.);
               }
               prov=sqrt(prov);
               prov2=sqrt(prov2);
               provt=sqrt(prov2*prov2+prov*prov);
               fresoc<<prov<<"  "<<prov2<<"  "<<provt<<"\n";
             }
           }
         }

       }

      for(int i=0; i<N; i++)
       {
         fevt[i]<<(((double) it)*ratetemp)<<"  "<<r1[i][0]/A<<"  "<<r1[i][1]/A<<"  "<<r1[i][2]/A<<"  0.71"<<"\n";
       }

       for(int i=0; i<N; i++)
       {
         for(int k=0; k<3; k++)
         {
           r0[i][k]=r1[i][k];
         }
       }
   }

   fresoc.close();

   fene.close();
   fpress.close();
//   std::cout<<"Dim: "<<dim<<"\n";
for(int i=0; i<N; i++)
{
  fevt[i].close();
}

    //dealloca
    delete [] r0mat;
    delete [] r1mat;
    delete [] v0mat;
    delete [] v1mat;
    delete [] rD0mat;
    delete [] cmat;
    delete [] r0;
    delete [] r1;
    delete [] v0;
    delete [] v1;
    delete [] f0;
    delete [] f1;
    delete [] rD0;
    delete [] press;
    delete [] c;
}
void confiniziale(int N,double l, double m, double T, double** r0,double** v0,double &ultval,long &ultvali,char s) {
    int i;
    double vp,vm,rg;//velocità più probabile
    double fmax; //massimo della funzione f
    double f,c,v,d;
    int ni;
    ni = (int) pow((double) N,1./3.);
    if(ni*ni*ni < N) ni++;

    vp=sqrt(2.*kB*T/m);
    vm=2./sqrt(M_PI)*vp;
    rg=(sqrt((3.*M_PI-8)/(2.*M_PI))*vp);
    fmax=maxwell_boltzmann( m, T, vp);
    i=0;
    for(int ix=0;ix<ni;ix++){
        for(int iy=0;iy<ni;iy++){
            for(int iz=0;iz<ni;iz++){
                if(i<N){
                 r0[i][0]=l/((double) ni)*ix;
                 r0[i][1]=l/((double) ni)*iy;
                 r0[i][2]=l/((double) ni)*iz;
                 if(s=='s'){
                c=0;
                 do{
                   drand(ultval,ultvali);
                     v=4.*vp*ultval;
                     f=maxwell_boltzmann( m, T, v);
                      drand(ultval,ultvali);
                     if(ultval<(f/fmax)) c=1;

                 }while (c<1);
                 //prima la direzione
                 d=0.;
                 for(int j=0;j<3;j++){
                   drand(ultval,ultvali);
                     v0[i][j]=ultval-0.5; //mi dà velocità random tra -0.5 e 0.5
                     d+=pow(v0[i][j],2.); //calcola vi quadro
                 }
                 d=sqrt(d); //calcola il modulo di vi
                 for(int j=0;j<3;j++) v0[i][j] *= v/d; //mi scala le velocità in dimensioni ragionevoli con vp
                i++;
                }

              else if(s=='n')
              {
                  for(int k=0; k<3; k++)
                  {
                    v0[i][k]=0;
                  }
                i++;
              }

            }

        }
    }
  }
  if(s!='s'||s!='n')std::cout<<"Errore di input"<<std::endl;
    //metto  a zero la velocità del centro di massa
    //tutte le masse sono uguali
    double vcm[3]= {0.,0.,0.};
    for (int i=0; i<N; i++) { //calcolo centro di massa
        for (int k=0; k<3; k++) {
            vcm[k]+=v0[i][k];
        }
    }
    for (int k=0; k<3; k++) vcm[k] /= ((double) N); //normalizzo per il numero di particelle
    for (int i=0; i<N; i++) {
        for (int k=0; k<3; k++) {
            v0[i][k] -= vcm[k]; //sposto tutte le velocità in modo che la vcm sia 0
        }
    }

}
double maxwell_boltzmann(double m,double T,double v){
    double f;
    f=sqrt(2./M_PI)*pow(m/(kB*T), 3./2.)*pow(v,2.)*exp(-m*pow(v,2.)/(2.*kB*T)); //distribuzione in coord polari già integrata negli angoli
    return f;
}

//gen numeri casuali (dovrebbe essere linear congruential), il c creato è tra 0 e 1
void drand(double &ultval,long &ultvali){

    ultvali=(ab*ultvali)%m;
    ultval=((double) ultvali)/((double) m);
}

double calcpressione(double m, int n,double v,double** v0)
{
   double somm=0;
   double d;
   m*=10e27;
   v*=10e27;
   for(int i=0; i<n; i++)
   {
     d=0;
     for(int j=0;j<3;j++){
         d+=pow(v0[i][j],2.); //calcola vi quadro
     }
     somm+=d;
   }
   somm*=(m*(1./3.)*(1./v));
   return somm;
}
bool dist(double **r1, int i, int j)
{
  bool b;
  double d=0;
  double lim=142e-12;
  for(int k=0; k<3; k++)
  {
     d+=pow(r1[i][k]-r1[j][k],2.);
  }
  d=sqrt(d);
  if(d<=lim)
  {
    b=true;
  }
  else{
    b=false;
  }
  return b;
}
void rivel(double **r1,double **v0,double **v1,int i,int j)
{
  double distc=1.42;
  double *n= new double[3];
  for(int k=0; k<3; k++)
  {
    n[k]=((r1[i][k]/A)-(r1[j][k]/A))*(1./distc);
  }
  double lav=0;
  for(int k=0; k<3; k++)
  {
    lav+=n[k]*(v1[i][k]-v1[j][k]);
  }
  for(int k=0; k<3; k++)
  {
    v0[i][k]=v1[i][k]-lav*n[k];
    v0[j][k]=v1[j][k]+lav*n[k];
  }
  delete [] n;
}
void correction(double **r1, double **v0,int i,int j,double r)
{

  double rate=0.00001*r;

   do {
     for(int k=0;k<3; k++){
     r1[i][k]=r1[i][k]-v0[i][k]*rate;
     r1[j][k]=r1[j][k]-v0[j][k]*rate;
   }
   //std::cout<<dist(r1,i,j)<<"  "<<r1[j][0]<<"  "<<r1[j][1]<<"  "<<r1[j][2]<<"  "<<"  "<<r1[i][0]<<"  "<<r1[i][1]<<"  "<<r1[i][2]<<"  "<<std::endl;
   }while(dist(r1,i,j)==true);
   for(int k=0;k<3; k++){
   r1[i][k]=r1[i][k]+v0[i][k]*rate*0.5;
   r1[j][k]=r1[j][k]+v0[j][k]*rate*0.5;
 }
}
