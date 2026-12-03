#include "fargo3d.h"
/*
void WriteBound(int o){
  #include "writebound.h"
}
*/

//void _CondInit(int o, FILE *f, FILE *stream2) {
void _CondInit(int FluidIndex) {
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
  real alpha_in;
  real alpha_out;
  real zeta;
  real rhod;
  real sigma;
  real alphanew;
  real wd;
  i = j = k = 0;

  srand48 (CPU_Rank);

  
  for (j=0; j<Ny+2*NGHY; j++) {
    for (i=0; i<Nx+2*NGHX; i++) {

      alpha_in      = 1.0e-4;
      alpha_out     = 5.0e-3;
      zeta          = 3.0;
      sigma         = 0.4;
      //alphanew         = alpha_in - (alpha_in-alpha_out)/2.0*(1.0+tanh((ymed(j)-zeta)/sigma));
      /*
      if (Fluidtype == GAS)
	if(i == 0)
	  fprintf(stream2, "%.15g\n", alphanew);
      */
      r     = Ymed(j);
      rf     = Ymin(j);
      omega = sqrt(G*MSTAR/r/r/r); //Keplerian frequency	
      omegaf = sqrt(G*MSTAR/rf/rf/rf);
      rhog = SIGMA0*pow(r/R0,-1)*exp(-r/2.0)+1e-20; //SIGMA0*pow(r/R0,-SIGMASLOPE);
      rhogf = SIGMA0*pow(rf/R0,-1)*exp(-rf/2.0)+1e-20; //SIGMA0*pow(rf/R0,-SIGMASLOPE);
      rhog2 = SIGMA0*pow(Ymed(j+1)/R0,-1)*exp(-Ymed(j+1)/2.0)+1e-20;//SIGMA0*pow(Ymed(j+1)/R0,-SIGMASLOPE);
      h0 = ASPECTRATIO;
      fi = FLARINGINDEX;
      h  = h0*pow(r,fi);
      hf  = h0*pow(rf,fi);
      //h  *= exp(-r/7.0);
      //hf *= exp(-r/7.0);
      sound = h*r*omega;
      size = AMIN*pow((AMAX/AMIN),(1.0*FluidIndex-1.0)/(1.0*NFLUIDS-2.0));
      ff = (pow(AMIN,4.0)*pow(AMAX/AMIN,GAMMADUST)-pow(AMAX,4.0))*pow(AMAX/AMIN,-GAMMADUST)/(pow(AMIN,3.0)*(pow(AMAX/AMIN,(GAMMADUST-4.0)/(1.0*NFLUIDS-2.0))-1.0)) + AMIN;
      //eps =  AMIN*EPSILON/ff*pow(size/AMIN,-GAMMADUST+4.0);
      //rhod = eps*rhog;
     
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
	  //INSPECT_INT(o);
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
	//epsi =  AMIN*EPSILON/ffi*pow(sizei/AMIN,-GAMMADUST+4.0);
	if (FluidIndex == 1){
	  epsi = EPSILON1;
	  sti = RHO_SOLID*sizei*M_PI/2.0/rhog;
	  stfi = RHO_SOLID*sizei*M_PI/2.0/rhogf;
	  SN += epsi/(1+sti*sti);
	  SNf += epsi/(1+stfi*stfi);
	  QN += epsi*sti/(1+sti*sti);
	  QNf += epsi*stfi/(1+stfi*stfi);
	}
	if (FluidIndex == 2){
	  epsi = EPSILON2;
	  sti = RHO_SOLID*sizei*M_PI/2.0/rhog;
	  stfi = RHO_SOLID*sizei*M_PI/2.0/rhogf;
	  SN += epsi/(1+sti*sti);
	  SNf += epsi/(1+stfi*stfi);
	  QN += epsi*sti/(1+sti*sti);
	  QNf += epsi*stfi/(1+stfi*stfi);
	}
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
	if(FluidIndex == 1){
	  rhod = SIGMA0*EPSILON1*pow(r/R0,-1)*exp(-r/2.0)+1e-20;
	}
	if(FluidIndex == 2){
	  rhod = SIGMA0*EPSILON2*pow(r/R0,-1)*exp(-r/2.0)+1e-20;
	  printf("FluidIndex: %d\n", FluidIndex);
	  INSPECT_REAL(rhod);
	}
	wd = h0*pow(64.9/20.0,1+fi);
	rho[l]  = rhod*exp(-pow(r-64.9/20.0,2)/2.0/wd/wd)+1e-20;
	//rho[l]  = rhod*exp(-pow(r/3.5,10));
	//if (Ymed(j)<2.5)
	//rho[l] = 1e-20;
#ifdef ISOTHERMAL
	cs[l]    = 0.0;
#elif ADIABATIC
	e[l] = 0.0;
#endif
	vphi[l]  = vpd+dvpd;
	vphi[l]  -= OMEGAFRAME*Ymed(j);
	vr[l]    = vrd+dvrd;
      }
      //rho[l] *= exp(-pow(r/3.5,10));
      /*
      if(i==0 && j==3){
	real vp2, r2, vr2;
	vp2 = vphi[l-NX];
	r2  = rho[l-NX];
	vr2 = vr[l-NX];
	fprintf(f, "%dXL:\n",o);
	fprintf(f, "\tCentered:\t|%.16e|a|\n",vp2);
	fprintf(f, "%dYL:\n",o);
	fprintf(f, "\tCentered:\t|%.16e|a|\n",r2);
	fprintf(f, "\tStaggered:\t|%.16e|%.16e|a|\n",vr2,vr[l]);
      }
      
      if(i==0 && j==(NY+NGHY+1)){
	real vpe,re,vre;
	vpe = vphi[l-NX];
	re = rho[l-NX];
	vre = vr[l-NX];
	fprintf(f, "%dXR:\n",o);
	fprintf(f, "\tCentered:\t|%.16e|a|\n",vpe);
	fprintf(f, "%dYR:\n",o);
	fprintf(f, "\tCentered:\t|%.16e|a|\n",re);
	fprintf(f, "\tStaggered:\t|%.16e|%.16e|a|\n",vr[l],vre);
	fprintf(f,"\n");
      }
      */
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

  o=p=0;
  /*
  char boundaries[100];
  sprintf(boundaries, "setups/%s/newboundaries.txt",SETUP);
  FILE *f = fopen(boundaries, "w");
  fprintf(f, "###################################################################################\n");
  fprintf(f, "#This file was generated automatically using the analytical solutions in condinit.c\n");
  fprintf(f, "###################################################################################\n");
  fprintf(f,"\n");
  fprintf(f, "NOBOUNDARY:\n");
  fprintf(f, "\tCentered:\t|a|a|\n");
  fprintf(f, "\tStaggered:\t|a|a|a|\n");
  fprintf(f, "\n");
  fprintf(f, "SYMMETRIC:\n");
  fprintf(f, "\tCentered:\t|a|a|\n");
  fprintf(f, "\n");
  fprintf(f, "ANTISYMMETRIC:\n");
  fprintf(f, "\tStaggered:\t|-a|0|a|\n");
  fprintf(f, "\n");
  */
  FILE *stream2;
  char fullname2[MAXLINELENGTH];
  sprintf (fullname2, "%s/alphavisc.par", OUTPUTDIR);
  stream2 = fopen_prs (fullname2,"w");
  
  SelectFluid(0);
  //_CondInit(0,f,stream2);
  _CondInit(0);
  fclose(stream2);
#ifdef SIZEDRAG
  FILE *stream;
  char fullname[MAXLINELENGTH];
  sprintf (fullname, "%s/dustsizes.par", OUTPUTDIR);
  stream = fopen_prs (fullname,"w");
#endif
#ifdef SIZEDRAG
  for(id_dust=1;id_dust<NFLUIDS;id_dust++){
    FluidIndex = id_dust;
    sprintf(dust_name,"dust%d",id_dust);
    Fluids[id_dust] = CreateFluid(dust_name,DUST);
    SelectFluid(id_dust);
    INSPECT_INT(id_dust);
    //_CondInit(id_dust, f, stream2);
    _CondInit(FluidIndex);
    real a,rs;
    if (id_dust == 1) {
      a = AMIN;
    }
    if (id_dust ==2) {
      a = AMAX;
    }
    //a = AMIN*pow((AMAX/AMIN),(1.0*id_dust-1.0)/(1.0*NFLUIDS-2.0));
    fprintf(stream, "%d\t%.15g\n", id_dust, a/(R0/(RFACTOR*R0_CGS)));
    rs = RHO_SOLID;
    //INSPECT_REAL(3.1415/2.0*a*rs/1.6e-4);
    ColRate(1.0/(a*rs), 0, id_dust,YES);
    }
    fclose(stream);
/*    
#else
  //We repeat the process for the dust fluids
  char dust_name[MAXNAMELENGTH];
  int id_dust;

  for(id_dust = 1; id_dust<NFLUIDS; id_dust++) {
    sprintf(dust_name,"dust%d",id_dust); //We assign different names to the dust fluids

    Fluids[id_dust]  = CreateFluid(dust_name, DUST);
    SelectFluid(id_dust);
    _CondInit(id_dust);

  }
*/
#endif
  //fclose(f);

  //int id_fluids = 0;
  /*
  for(id_fluids=0;id_fluids<NFLUIDS;id_fluids++){
    WriteBound(id_fluids);
    }
  */
  
#ifdef GPU
  DevMemcpyH2D(Alpha_d,Alpha,sizeof(real)*NFLUIDS*NFLUIDS);
#endif
  
}
