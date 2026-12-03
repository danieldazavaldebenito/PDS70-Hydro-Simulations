#ifndef ALPHA_PROFILE_H
#define ALPHA_PROFILE_H

#ifdef __CUDACC__
#define ALPHA_HD __host__ __device__
#else
#define ALPHA_HD
#endif

static inline ALPHA_HD real AlphaProfileValue(
    real radius,
    real alpha_inner,
    real alpha_outer,
    real transition_radius,
    real transition_width) {

  return alpha_outer
       + 0.5*(alpha_inner-alpha_outer)
       *(1.0-tanh((radius-transition_radius)/transition_width));
}

#endif