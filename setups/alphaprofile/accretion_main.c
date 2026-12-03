#include "fargo3d.h"

void Accretion_Main(real dt) {
  int p, i;
  real pmx, pmy, global_accreted[3];
  //for (p=0; p<Sys->nb; p++){
  if (PhysicalTime > 2500*2*M_PI){ 
    for (p=0; p<2; p++){
      //pre-calculate momentum of planet
      pmx = Sys->mass[p]*Sys->vx[p];
      pmy = Sys->mass[p]*Sys->vy[p];
      FARGO_SAFE(GasAccretion(dt, p));
      i = 3*p;
#ifdef FLOAT
      MPI_Allreduce(&accretedmass[i],global_accreted,3,MPI_FLOAT,MPI_SUM,MPI_COMM_WORLD);
#else
      MPI_Allreduce(&accretedmass[i],global_accreted,3,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
#endif
      accretedmass[i]   = global_accreted[0];
      accretedmass[i+1] = global_accreted[1];
      accretedmass[i+2] = global_accreted[2];
      Sys->mass[p] += global_accreted[0];
      //update momenutm of planet and then devide by mass to update velocities
      pmx += global_accreted[1];
      pmy += global_accreted[2];
      Sys->vx[p] = pmx/Sys->mass[p];
      Sys->vy[p] = pmy/Sys->mass[p];
    }
  }
}
