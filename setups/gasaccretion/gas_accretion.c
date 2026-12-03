//<FLAGS>
//#define __GPU
//#define __NOPROTO
//<\FLAGS>

//<INCLUDES>
#include "fargo3d.h"
//<\INCLUDES>

// Calculates mass accretion from planets

void GasAccretion_cpu(real dt, int p) {

//<USER_DEFINED>
  INPUT(Density);
  INPUT(Vx);
  INPUT(Vy);
  OUTPUT(Density);
  OUTPUT(Acc_mass);
  OUTPUT(Dmom_x);
  OUTPUT(Dmom_y);
//<\USER_DEFINED>

//<EXTERNAL>
  real* dens = Density->field_cpu;
  real* vx = Vx->field_cpu;
  real* vy = Vy->field_cpu;
  real* accmass = Acc_mass->field_cpu;
  real* dmomx = Dmom_x->field_cpu;
  real* dmomy = Dmom_y->field_cpu;
  real x = Sys->x[p];
  real y = Sys->y[p];
  real z = Sys->z[p];
  real mp = Sys->mass[p];
  real oframe = OMEGAFRAME;
  real mstar = MSTAR;
  int pitch  = Pitch_cpu;
  int stride = Stride_cpu;
  int size_x = Nx+NGHX;
  int size_y = Ny+NGHY;
  int size_z = Nz+NGHZ;
//<\EXTERNAL>

//<INTERNAL>
  int i;
  int j;
  int k;
  int ll;
  int llxp;
  int llyp;
  real cellmass;
  real distance;
  real dist2;
  real dx;
  real dy;
  real dz;
  real InvDist3; 
  real hill_cut; 
  real planet_distance;
  real roche;
  real acc_factor;
  real facc;
  real vr;
  real vphi;
  real vxc;
  real vyc;
//<\INTERNAL>

//<CONSTANT>
// real Sxi(Nx);
// real Sxj(Ny+2*NGHY);
// real Syj(Ny+2*NGHY);
// real Szj(Ny+2*NGHY);
// real Sxk(Nz+2*NGHZ);
// real Syk(Nz+2*NGHZ);
// real Szk(Nz+2*NGHZ);
// real InvVj(Ny+2*NGHY);
// real xmin(Nx+2*NGHX+1);
// real ymin(Ny+2*NGHY+1);
// real zmin(Nz+2*NGHZ+1);
//<\CONSTANT>

//<MAIN_LOOP>

  i = j = k = 0;
#ifdef Z
  for (k=NGHZ; k<size_z; k++) {
#endif
#ifdef Y
    for (j = NGHY; j<size_y; j++) {
#endif
#ifdef X
      for (i = NGHX; i<size_x; i++) {
#endif

//<#>
	/* Warning: Vol(i,j,k) must be also used
	   for 2D simulations (ie: surface area). */
	ll = l;
	llxp = lxp;
	llyp = lyp;
	cellmass = Vol(i,j,k)*dens[ll];
	
	//rh = pow(mp/3./MSTAR, 1./3.)*sqrt(x*x+y*y+z*z);
	roche = sqrt(x*x+y*y+z*z)*pow((1.0/3.0*mp/mstar),1.0/3.0);
#ifdef CARTESIAN
	dx = xmed(i)-x;
	dy = ymed(j)-y;
	dz = zmed(k)-z;
#endif
#ifdef CYLINDRICAL
	dx = ymed(j)*cos(xmed(i))-x;
	dy = ymed(j)*sin(xmed(i))-y;
	dz = zmed(k)-z;
#endif
#ifdef SPHERICAL
	dx = ymed(j)*cos(xmed(i))*sin(zmed(k))-x;
	dy = ymed(j)*sin(xmed(i))*sin(zmed(k))-y;
	dz = ymed(j)*cos(zmed(k))-z;
#endif
	dist2 = dx*dx+dy*dy+dz*dz;
	  /* New default exclusion function */

	planet_distance=sqrt(dist2);

  if (planet_distance/roche <= 0.45)//.45
	  acc_factor  = 2./3.;
	else if (planet_distance/roche <= 0.9) //.90
	  acc_factor = 2./3.*pow(cos(M_PI*(planet_distance/roche-0.45)),4.0);
	else
	  acc_factor = 0.0;
	
	facc = dt * acc_factor * sqrt(G*mstar/ymed(j)/ymed(j)/ymed(j))/2/M_PI * 0.30102999566;
	if (facc>1.0) printf("Error! In gasaccretion facc>1\n");
	if (facc<0.0) printf("Error! In gasaccretion facc<0\n");
	/*
	facc = 0.0;
	if ((planet_distance/roche <= 0.75) && (dens[ll]>1e-10))
	  facc = 0.6;
	*/
	//else
	  //  facc = 0.0;
	accmass[ll] =  facc*cellmass;
	dens[ll] *= 1.0 - facc;
	//We need to add the momentum of the accreted material to the planet
	vphi = 0.5*(vx[ll] + vx[llxp]) + ymed(j)*oframe;// those velocities still need to be transformed to cartesian
	vr = 0.5*(vy[ll] + vy[llyp]);
	vxc = vr * cos(xmed(i)) - vphi * sin(xmed(i));
	vyc = vr * sin(xmed(i)) + vphi * cos(xmed(i));
	dmomx[ll] = accmass[ll] * vxc;
	dmomy[ll] = accmass[ll] * vyc;
	 
//<\#>
	
#ifdef X
      }
#endif
#ifdef Y
    }
#endif
#ifdef Z
  }
#endif
//<\MAIN_LOOP>

//<LAST_BLOCK>
 accretedmass[0+3*p]  = reduction_full_SUM(Acc_mass, NGHY, Ny+NGHY, NGHZ, Nz+NGHZ);
 accretedmass[1+3*p]  = reduction_full_SUM(Dmom_x, NGHY, Ny+NGHY, NGHZ, Nz+NGHZ);
 accretedmass[2+3*p]  = reduction_full_SUM(Dmom_y, NGHY, Ny+NGHY, NGHZ, Nz+NGHZ);
//<\LAST_BLOCK>
}
