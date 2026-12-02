#include <sstream>
#include <sys/stat.h>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <cmath>
#include <vector>
#include <limits>
#include <algorithm>
#include <gsl/gsl_deriv.h>

#include "lightcurveGenerator.h"
#include "backupGenerator.h"
#include "astroFns.h"
#include "VBMicrolensingLibrary.h"
#include "fs.h"
#include "src_cld.h"
#include "lens_binary.h"
#include "cd.h"

#define DEBUGVAR 0

using namespace std;

// Context struct for GSL derivative wrapper
struct DerivContext {
    int param;
    int idx;
    filekeywords* Paramfile;
    event* Event;
    obsfilekeywords* World;
    bool failed = false;  // set when a VBM call in this evaluation recorded an error
};

// Record a VBM error (timeout or failed calculation) raised by one Fisher
// derivative call. Each top-level VBM call clears LastError, so this must run
// right after every call. The first error's message is kept for the log; the
// caller records which epoch and parameter failed. What happens to the event
// is decided after all derivatives are computed (VBM_FISHER_ERROR_MODE).
static bool record_vbm_error(event* Event, filekeywords* Paramfile)
{
  VBMicrolensing* vbm = Event->vbm;
  if (!vbm->HasLastError())
    return false;

  const VBMicrolensing::LastError& err = vbm->GetLastError();
  if (Event->vbm_error_message.empty())
    {
      Event->vbm_error_category = static_cast<int>(err.category);
      Event->vbm_error_source = err.where;
      Event->vbm_error_message = err.message;
    }
  if (Paramfile->verbosity >= 2)
    cout << "VBM error in BinaryMag2 (fisher): " << err.message << endl;
  vbm->ClearLastError();
  return true;
}

// Average up to three computed same-observer neighbours on each side into
// column `col` at every epoch flagged in `fill`. Entries with no usable
// neighbour are left unchanged.
static void interpolate_from_neighbours(event* Event, int col, const vector<bool>& fill)
{
  const int n = Event->nepochs;
  for (int idx = 0; idx < n; ++idx)
    {
      if (!fill[idx]) continue;
      double interp = 0.0;
      int count = 0;
      for (int offset = 1; offset <= 3; ++offset)
	for (int j = -1; j <= 1; j += 2)
	  {
	    int neighbor = idx + j * offset;
	    if (neighbor >= 0 && neighbor < n &&
		Event->obsidx[neighbor] == Event->obsidx[idx])
	      {
		double val = Event->dF[col * n + neighbor];
		if (!std::isnan(val))
		  {
		    interp += val;
		    ++count;
		  }
	      }
	  }
      if (count > 0)
	Event->dF[col * n + idx] = interp / count;
    }
}

// GSL derivative wrapper using context struct
static double deriv_wrapper(double x, void* p)
{
  DerivContext* ctx = static_cast<DerivContext*>(p);
  
  filekeywords* Paramfile = ctx->Paramfile;
  event* Event = ctx->Event;
  obsfilekeywords* World = ctx->World;
  int param = ctx->param;
  int idx = ctx->idx;

  double logq = log10(Event->p_q[0]);
  double logs = log10(Event->p_s0[0]);
  double logtE = log10(Event->tE_r);
  double logrs = log10(Event->rs);
  double piEN = Event->piEN;
  double piEE = Event->piEE;

  double t0 = Event->t0, u0 = Event->u0;

  double rot = atan2(Event->p_y0[0],Event->p_x0[0]);
  
    
  switch (param)
    {
    case 0: t0 += x; break;
    case 1: logtE += x; break;
    case 2: u0 += x; break;
    case 3: rot += x; break;
    case 4: logs += x; break;
    case 5: logq += x; break;
    case 6: logrs += x; break;
    case 7: piEN += x; break;
    case 8: piEE += x; break;
    }

  double tE = pow(10, logtE);
  double q = pow(10, logq);
  double s = pow(10, logs);
  double rs = pow(10, logrs); 
  double m1 = 1.0 / (1.0 + q);
  //double origin = (1.0 - m1) * (-s);
  double a1 = -q*s/(1+q);

  double cr = cos(-rot);
  double sr = sin(-rot);

  int obsidx = Event->obsidx[idx];
  int shiftedidx = idx - Event->nepochsvec[obsidx];

  // Without parallax, use the event's configured trajectory angle directly.
  double alpha = Event->alpha * TO_RAD;
  if (Paramfile->pllxMultiplyer)
    {
      // Each model call may follow a different finite-difference perturbation.
      // Rebuild this observer's direction and this epoch's shift from the
      // current parameters so an earlier call cannot leave parallax state behind.
      Event->pllx[obsidx].provide_observables_NE(piEN, piEE, tE, Event->thE);
      double phi_pi = atan2(Event->pllx[obsidx].mulam_r, Event->pllx[obsidx].mubet_r);
      alpha = phi_pi - pi;
      Event->pllx[obsidx].compute_tushifts(shiftedidx);
    }
  double cosa = cos(alpha), sina = sin(alpha);

  double tt = (Event->epoch[idx] - t0) / tE;
  double uu = u0;
  if (Paramfile->pllxMultiplyer) {
    tt += Event->pllx[obsidx].tshift[shiftedidx];
    uu += Event->pllx[obsidx].ushift[shiftedidx];
  }

  //double xs = tt * cosa - uu * sina + origin;
  //double ys = tt * sina + uu * cosa;

  // The source track starts at the primary, while BinaryMag2 uses the binary
  // center of mass as its origin. Translate the primary to that origin once.
  double xl1 = a1 * cos(rot);
  double yl1 = a1 * sin(rot);

  double xs0 = uu * sina + tt * cosa + xl1;
  double ys0 = -uu * cosa + tt * sina + yl1;


  double xsi = cr*xs0 - sr*ys0;
  double ysi = sr*xs0 + cr*ys0;
  
  double limb_gamma=Paramfile->LD_GAMMA;
  Event->vbm->a1=limb_gamma;

  double amp=Event->vbm->BinaryMag2(s, q, xsi, ysi, rs);
  if (record_vbm_error(Event, Paramfile))
    {
      ctx->failed = true;
      return std::numeric_limits<double>::quiet_NaN();
    }

  // Flux-only evaluations use param=-1 and do not need per-call debug output.
  if (param >= 0)
    cout << Event->id << " " << param << " " << x << " " << xl1 << " " << yl1 << " " << xs0 << " " << ys0 << " " << xsi << " " << ysi << " " << rot << " " << alpha << " " << a1 << " " << t0 << " " << tE << " " << u0 << " " << s << " " << q << " " << rs << " " << piEN << " " << piEE << " " << amp << endl;

  return amp;
}

void fisherMatrix(filekeywords* Paramfile, event* Event,
                  obsfilekeywords World[], slcat* Sources, slcat* Lenses)
{
  if (Paramfile->verbosity>0) 
    cout << "Calculating Fisher matrix for event " << Event->id << endl;

  const int Nparams = (Paramfile->pllxMultiplyer == 0 ? 7 : 9);
  const int Nobsparams = 2 * Paramfile->numobservatories;
  const int Ntotparams = Nparams + Nobsparams;

  if (Paramfile->verbosity>0)
    cout << "Nparams=" << Nparams << " Ntotparams=" << Ntotparams << endl;

  //case 0: t0 += x; break;
  //case 1: logtE += x; tE = pow(10, logtE); break;
  //case 2: u0 += x; break;
  //case 3: rot += x; break;
  //case 4: logs += x; break;
  //case 5: logq += x; break;
  //case 6: rs = pow(10, log10(Event->rs) + x); break;
  //case 7: piEN += x; break;
  //case 8: piEE += x; break;
  vector<double> step(Ntotparams);
  for (int i = 0; i < Nparams; ++i)
    {
      //double base = (i < Event->params.size()) ? std::max(fabs(Event->params[i]), 1.0) : 1.0; //MP: I have no idea what this was doing
      
      if (i == 6) step[i] = 1.0e-3;
      else if (i == 7 || i == 8) step[i] = 1.0e-4*Event->piE;
      else if (i == 3) { step[i] = 1.0e-4; } // alpha is stored in degrees; multiply by TO_RAD so δalpha is in radians 
      else step[i] = 1e-4;
    }

  Event->dF.clear();
  Event->dF.resize(Ntotparams * Event->nepochs, 0.0);
  // Bit p is set when parameter p's derivative failed at that epoch; the
  // flux-model evaluation (Fbase/fs columns) uses kFluxFailBit.
  const int kFluxFailBit = 1 << 30;
  Event->fisher_fail_mask.assign(Event->nepochs, 0);
  Event->fisher_epoch_dropped.assign(Event->nepochs, false);
  const int mode = Paramfile->vbm_fisher_error_mode;
  // Interpolation is never applied within 0.2 tE of t0 (existing rule).
  auto near_peak = [&](int idx) {
    return fabs(Event->epoch[idx] - Event->t0) < 0.2 * Event->tE_r;
  };

  for (int param = 0; param < Nparams; ++param)
    {
      DerivContext ctx{param, 0, Paramfile, Event, World};
      gsl_function F;
      F.function = &deriv_wrapper;
      F.params   = &ctx;

      if (Paramfile->verbosity>0)
	cout << "Calculating derivatives for param " << param << endl;

      vector<bool> suppressDerivative(Event->nepochs, false);
      for (int idx = 0; idx < Event->nepochs; ++idx)
	{
	  ctx.idx = idx;
	  ctx.failed = false;
	  double result = 0.0, abserr = 0.0;
	  gsl_deriv_central(&F, 0.0, step[param], &result, &abserr);
	  int obsidx = Event->obsidx[idx];
	  double fs = Event->fs[obsidx];
	  int index = param * Event->nepochs + idx;
	  if (ctx.failed)
	    {
	      // VBM failed for this epoch: keep going so every failure is
	      // counted. Only mode 3 may fill it from neighbours.
	      Event->fisher_fail_mask[idx] |= (1 << param);
	      Event->dF[index] = std::numeric_limits<double>::quiet_NaN();
	      suppressDerivative[idx] = (mode == 3) && !near_peak(idx);
	      continue;
	    }
	  double snr = fabs(result) / (abserr + 1e-12);
	  bool suppress = std::isnan(result) || std::isnan(abserr) ||
	    ((param == 6) ? (snr < 1.0) : (snr < 3.0));
	  // Preserve the existing signal-to-noise and anomaly-window decision; defer
	  // replacement until every epoch has its raw derivative.
	  suppressDerivative[idx] = suppress && !near_peak(idx);
	  Event->dF[index] = result * fs;
	} //end for idx

      // Fill every epoch before interpolation so future neighbours are real values.
      // Keep neighbours on the same observer: adjacent array entries can cross
      // observer boundaries, where parallax tracks and sampling differ.
      interpolate_from_neighbours(Event, param, suppressDerivative);

      if (Paramfile->pllxMultiplyer && (param == 7 || param == 8 || param == 1))
	{
	  // These parameters change the parallax projection during differentiation.
	  // Restore all observers to the event values before the next parameter pass.
	  for(int obsidx=0;obsidx<Paramfile->numobservatories;obsidx++)
	    {
	      Event->pllx[obsidx].provide_murel_h_lb(Event->murel_l,Event->murel_b,
						     Event->piE, Event->thE);
	      Event->pllx[obsidx].compute_tushifts();
	    }
	}
      
    } //end for param

  if (Paramfile->verbosity>0)
    cout << "Computing flux derivatives" << endl;
      
  vector<bool> fluxFailed(Event->nepochs, false);
  for (int idx = 0; idx < Event->nepochs; ++idx)
    {
      int obsidx = Event->obsidx[idx];
      int base = (Nparams + obsidx * 2) * Event->nepochs + idx;
      DerivContext ctx{-1, idx, Paramfile, Event, World};
      // Fisher flux terms use its fixed projected lens geometry. Event->Atrue
      // may instead contain the general generator's live orbital motion.
      const double amp = deriv_wrapper(0.0, &ctx);
      if (ctx.failed)
	{
	  Event->fisher_fail_mask[idx] |= kFluxFailBit;
	  fluxFailed[idx] = true;
	}
      Event->dF[base] = 1.0 + Event->fs[obsidx] * (amp - 1.0);
      Event->dF[base + Event->nepochs] = amp - 1.0;
    }

  int nfailed = 0;
  for (int idx = 0; idx < Event->nepochs; ++idx)
    if (Event->fisher_fail_mask[idx]) ++nfailed;

  if (nfailed > 0)
    {
      if (mode == 3)
	{
	  // Fill failed flux terms the same way, column by column per observer.
	  vector<bool> fill(Event->nepochs, false);
	  for (int idx = 0; idx < Event->nepochs; ++idx)
	    fill[idx] = fluxFailed[idx] && !near_peak(idx);
	  for (int obs = 0; obs < Paramfile->numobservatories; ++obs)
	    {
	      interpolate_from_neighbours(Event, Nparams + 2 * obs, fill);
	      interpolate_from_neighbours(Event, Nparams + 2 * obs + 1, fill);
	    }
	}

      if (mode == 2 || mode == 3)
	{
	  // Drop every failed epoch that still has a missing derivative (all of
	  // them in mode 2; in mode 3, those near the peak or with no usable
	  // neighbour). A dropped epoch is left out of the Fisher sum, so all of
	  // its derivatives are NaN in the .lc.
	  for (int idx = 0; idx < Event->nepochs; ++idx)
	    {
	      if (!Event->fisher_fail_mask[idx]) continue;
	      bool missing = (mode == 2);
	      for (int col = 0; col < Ntotparams && !missing; ++col)
		missing = std::isnan(Event->dF[col * Event->nepochs + idx]);
	      if (!missing) continue;
	      Event->fisher_epoch_dropped[idx] = true;
	      for (int col = 0; col < Ntotparams; ++col)
		Event->dF[col * Event->nepochs + idx] = std::numeric_limits<double>::quiet_NaN();
	    }
	}
      else
	{
	  // Modes 0 and 1: no usable derivatives for this event.
	  std::fill(Event->dF.begin(), Event->dF.end(), std::numeric_limits<double>::quiet_NaN());
	}
    }

  if (Paramfile->verbosity>0)
    cout << "All fisher derivatives calculated" << endl;

}

bool fisherVbmErrorNoMatrix(filekeywords* Paramfile, event* Event,
                            int* nfailed, int* ndropped)
{
  *nfailed = 0;
  *ndropped = 0;
  for (int idx = 0; idx < int(Event->fisher_fail_mask.size()); ++idx)
    {
      if (Event->fisher_fail_mask[idx]) ++*nfailed;
      if (Event->fisher_epoch_dropped[idx]) ++*ndropped;
    }
  const int mode = Paramfile->vbm_fisher_error_mode;
  if (*nfailed == 0 || mode == 2 || mode == 3)
    return false;  // modes 2 and 3 go on without the dropped epochs

  if (mode == 0)
    {
      // Discard the event like a lightcurve VBM error.
      Event->lcerror = (Event->vbm_error_category ==
                        static_cast<int>(VBMTimeoutError::TimeoutCategory::Unknown))
        ? LCGEN_VBM_ERR : LCGEN_TIMEOUT_ERR;
      Event->detected = 0;
      Event->deterror = 0;
      Event->outputthis = 0;
    }
  return true;
}
