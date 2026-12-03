#include "fargo3d.h"

void Accretion_Main(real dt) {
  int p, i;
  real pmx, pmy;
  //for (p=0; p<Sys->nb; p++){
  if (PhysicalTime > 2500*2*M_PI){ 
    for (p=0; p<2; p++){
      //pre-calculate momentum of planet
      pmx = Sys->mass[p]*Sys->vx[p];
      pmy = Sys->mass[p]*Sys->vy[p];
      int gpu_id = p;
      FARGO_SAFE(GasAccretion(dt, p));
      i = 0 + 3*p;
      Sys->mass[p] += accretedmass[i];
      //update momenutm of planet and then devide by mass to update velocities
      pmx += accretedmass[i+1];
      pmy += accretedmass[i+2];
      Sys->vx[p] = pmx/Sys->mass[p];
      Sys->vy[p] = pmy/Sys->mass[p];
    }
  }
}
