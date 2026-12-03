#include <stdio.h>
#include <globes/globes.h>
int main(int argc, char **argv) {
  (void)argc;
  glbInit(argv[0]);
  glbSetVerbosityLevel(2);
  if (glbInitExperiment("DUNE_GLoBES.glb", &glb_experiment_list[0], &glb_num_of_exps) < -1 || glb_num_of_exps != 1) return 2;
  glb_params p = glbAllocParams();
  glbDefineParams(p, .5903, .1500, .8660, 0.0, 7.39e-5, 2.451e-3 + 7.39e-5);
  glbSetDensityParams(p, 1.0, GLB_ALL);
  glbSetOscillationParameters(p);
  /* FHC numu signal is the 21st channel in the public AEDL file. */
  int channel = 20;
  double exposure = glbGetRunningTime(0, 0) * glbGetSourcePower(0, 0) * 1.0e20;
  if (glbGetNumberOfChannels(0) <= channel || glbGetNumberOfBins(0) != 80 || exposure <= 0.) return 3;
  glbSetRates();
  const double *counts = glbGetChannelRatePtr(0, channel, GLB_POST);
  const double *energies = glbGetBinCentersListPtr(0);
  const double *widths = glbGetBinSizeListPtr(0);
  if (!counts || !energies || !widths) return 4;
  printf("reco_min_gev,reco_max_gev,native_events_per_bin_per_pot\n");
  for (int j=0; j<80; ++j) printf("%.9g,%.9g,%.16g\n",energies[j]-.5*widths[j],energies[j]+.5*widths[j],counts[j]/exposure);
  glbFreeParams(p);
  return 0;
}
