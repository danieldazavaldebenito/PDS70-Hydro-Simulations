#include "fargo3d.h"
#include "alphaprofile.h"

void _CondInit(int o) {
  int i,j,k;
  
  real *vphi = Vx->field_cpu;
  real *vr   = Vy->field_cpu;
  real *rho  = Density->field_cpu;  
#ifdef ADIABATIC
  real *e   = Energy->field_cpu;
#endif
#ifdef ISOTHERMAL
  real *cs   = Energy->field_cpu;
#endif

  real r, rf, omega, omegaf, rhog, rhogf, rhog2, h0, fi, h, hf, sound, size, ff, eps, st, stf, st2, vk, vkf, dlogP_dlogr, eta, etaf, b, bf, vpg, vrg, vrd, vrd2, vpd, SN, QN, SNf, QNf, sizei, ffi, epsi, sti, stfi, dlogb_dlogr, dlogb_dlogrf, xeta, xetaf, Psi, Psif, dvrg, dvrgc, dvpg, dvpgf, dvrd, dvpd;
  real rhod;
  real wd, bump_profile, profile_normalization;

  i = j = k = 0;

  srand48 (CPU_Rank);

  
  for (j=0; j<Ny+2*NGHY; j++) {
    for (i=0; i<Nx+2*NGHX; i++) {
      r     = Ymed(j);
      rf     = Ymin(j);
      omega = sqrt(G*MSTAR/r/r/r); //Keplerian frequency	
      omegaf = sqrt(G*MSTAR/rf/rf/rf);
      rhog = SIGMA0*pow(r/R0,-1)*exp(-r/2.0)+1e-20; 
      rhogf = SIGMA0*pow(rf/R0,-1)*exp(-rf/2.0)+1e-20; 
      rhog2 = SIGMA0*pow(Ymed(j+1)/R0,-1)*exp(-Ymed(j+1)/2.0)+1e-20;
      h0 = ASPECTRATIO;
      fi = FLARINGINDEX;
      h  = h0*pow(r,fi);
      hf  = h0*pow(rf,fi);
      sound = h*r*omega;
      size = AMIN*pow((AMAX/AMIN),(1.0*o-1.0)/(1.0*NFLUIDS-2.0));
      ff = (pow(AMIN,4.0)*pow(AMAX/AMIN,GAMMADUST)-pow(AMAX,4.0))*pow(AMAX/AMIN,-GAMMADUST)/(pow(AMIN,3.0)*(pow(AMAX/AMIN,(GAMMADUST-4.0)/(1.0*NFLUIDS-2.0))-1.0)) + AMIN;
      eps =  AMIN*EPSILON/ff*pow(size/AMIN,-GAMMADUST+4.0);
      rhod = eps*rhog;
     
      if(Fluidtype==DUST){
#ifdef STOKES
	st = 1.0/(pow(sqrt(10.0),o)*INVST/sqrt(10.0));
#endif
#ifdef SIZEDRAG
	st = RHO_SOLID*size*M_PI/2.0/rhog;
	stf = RHO_SOLID*size*M_PI/2.0/rhogf;
	st2 = RHO_SOLID*size*M_PI/2.0/rhog2;
#endif
	if(j==5 && i==100){
	INSPECT_REAL(st);
	}
      }
	
	
      vk   = omega*Ymed(j);  //cell centered vk
      vkf  = omegaf*Ymin(j);  //face centered vk
            
      dlogP_dlogr = -SIGMASLOPE-1.0+2*fi;
      eta = h*h/2.0*dlogP_dlogr;
      etaf = hf*hf/2.0*dlogP_dlogr;
      b = sqrt(1.0+2*eta);
      bf = sqrt(1.0+2*etaf);

      //Background fields
      vpg = b*vk;
      vrg = 0.0;
                  
      if(Fluidtype==DUST){
	vrd = 0.0;
	vpd = vk;
      }

      SN = 0.0;
      QN = 0.0;
      SNf = 0.0;
      QNf = 0.0;
      for (int ind=1;ind<NFLUIDS;ind++){
	sizei = AMIN*pow((AMAX/AMIN),(1.0*ind-1.0)/(1.0*NFLUIDS-2.0));
	ffi = (pow(AMIN,4.0)*pow(AMAX/AMIN,GAMMADUST)-pow(AMAX,4.0))*pow(AMAX/AMIN,-GAMMADUST)/(pow(AMIN,3.0)*(pow(AMAX/AMIN,(GAMMADUST-4.0)/(1.0*NFLUIDS-2.0))-1.0)) + AMIN;
	epsi =  AMIN*EPSILON/ffi*pow(sizei/AMIN,-GAMMADUST+4.0);
      }
      dlogb_dlogr = (2*fi)*h0*h0*dlogP_dlogr*pow(Ymed(j),2*fi) / (2*h0*h0*dlogP_dlogr*pow(Ymed(j),2*fi)+2.0);
      dlogb_dlogrf = (2*fi)*h0*h0*dlogP_dlogr*pow(Ymin(j),2*fi) / (2*h0*h0*dlogP_dlogr*pow(Ymin(j),2*fi)+2.0);
      xeta = b*(0.5+dlogb_dlogr);
      xetaf = bf*(0.5+dlogb_dlogrf);
      Psi  = 1.0/((SN+b)*(SN+2.0*xeta)+QN*QN);
      Psif  = 1.0/((SNf+bf)*(SNf+2.0*xetaf)+QNf*QNf);

      //Perturbations from background:
      dvrg = -2.0*bf*QNf*Psif*(bf-1.0)*vkf;
      dvrgc = -2.0*b*QN*Psi*(b-1.0)*vk;
      dvpg = -((SN+2*xeta)*SN + QN*QN)*Psi*(b-1.0)*vk;
      dvpgf = -((SNf+2*xetaf)*SNf + QNf*QNf)*Psif*(bf-1.0)*vkf;
      if(Fluidtype==DUST){
	dvrd = 2*stf/(1+stf*stf)*(bf-1)*vkf + (dvrg+2*stf*dvpgf)/(1+stf*stf);
	dvpd = 1.0/(1+st*st)*(b-1)*vk + (2*dvpg-st*dvrgc)/(2*(1.0+st*st));
      }

	
      if (Fluidtype == GAS) {
	rho[l]   = rhog;
#ifdef ISOTHERMAL
	cs[l]    = sound;
#elif ADIABATIC
	e[l] = pow(sound,2)*rhog/(GAMMA-1.0);
#endif

	vphi[l]  = vpg+dvpg;
	vr[l]    = vrg+dvrg;
	vphi[l]  -= OMEGAFRAME*Ymed(j);

      }
      
      if (Fluidtype == DUST) {
	wd = 2.0*h0*pow(64.9/22.7,1+fi);

  rho[l]  = rhod*exp(-pow(r-64.9/22.7,2.0)/2.0/wd/wd)+1e-20;

  //bump_profile = exp(-0.5*pow((r-60.0/22.724)/5.0/22.724, 2.0));

  //profile_normalization = 1.0 + 0.05*5.0/22.724/wd;

  //rho[l] =rhod*(exp(-pow(r-64.9/20.0,2.0)/2.0/wd/wd) + 0.05*bump_profile)/profile_normalization+ 1e-20;

#ifdef ISOTHERMAL
	cs[l]    = 0.0;
#elif ADIABATIC
	e[l] = 0.0;
#endif
	vphi[l]  = vpd+dvpd;
	vphi[l]  -= OMEGAFRAME*Ymed(j);
	vr[l]    = vrd+dvrd;
      }
    }
  }
}



void CondInit() {
#ifdef SIZEDRAG
  RHO_SOLID *= MSTAR/(MFACTOR*MSTAR_CGS) / pow(R0/(RFACTOR*R0_CGS),3);
  AMIN *= R0/(RFACTOR*R0_CGS);
  AMAX *= R0/(RFACTOR*R0_CGS);
#endif

//
  Fluids[0] = CreateFluid("gas",GAS); 
//  
  char dust_name[MAXNAMELENGTH];
  int o;
  int id_dust;
  int p;
  int j;
real alpha_value;

  o=p=0;
  FILE *stream2;
  char fullname2[MAXLINELENGTH];

  sprintf(fullname2, "%salphavisc_rank%06d.dat", OUTPUTDIR, CPU_Rank);

  stream2 = fopen_prs(fullname2, "w");

  fprintf(stream2, "# global_j radius alpha\n");

  for (j=NGHY; j<Ny+NGHY; j++) {
  #ifdef ALPHAPROFILE
    alpha_value = AlphaProfileValue(
        Ymed(j),
        ALPHAINNER,
        ALPHAOUTER,
        ALPHATRANSITION,
        ALPHAWIDTH);
  #else
    alpha_value = ALPHA;
  #endif

    fprintf(stream2,"%d %.16e %.16e\n",Y0+j-NGHY,Ymed(j),alpha_value);
  }

  fclose(stream2);

  SelectFluid(0);
  _CondInit(0);
#ifdef SIZEDRAG
  FILE *stream;
  char fullname[MAXLINELENGTH];
  sprintf (fullname, "%s/dustsizes.par", OUTPUTDIR);
  stream = fopen_prs (fullname,"w");
#endif
#ifdef SIZEDRAG
  for(id_dust=1;id_dust<NFLUIDS;id_dust++){
    sprintf(dust_name,"dust%d",id_dust);
    Fluids[id_dust] = CreateFluid(dust_name,DUST);
    SelectFluid(id_dust);
    INSPECT_INT(id_dust);
    _CondInit(id_dust);
    real a,rs;
    a = AMIN*pow((AMAX/AMIN),(1.0*id_dust-1.0)/(1.0*NFLUIDS-2.0));
    fprintf(stream, "%d\t%.15g\n", id_dust, a/(R0/(RFACTOR*R0_CGS)));
    rs = RHO_SOLID;
    ColRate(1.0/(a*rs), 0, id_dust,YES);
    }
    fclose(stream);
#endif
  
#ifdef GPU
  DevMemcpyH2D(Alpha_d,Alpha,sizeof(real)*NFLUIDS*NFLUIDS);
#endif
  
}
