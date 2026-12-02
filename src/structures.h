#include<vector>
#include<string>
#include<unordered_map>

#include "definitions.h"
#include "image.h"
#include "columnCodes.h"
#include "zodiacalLight.h"
#include "ephem.h"
#include "parallax.h"
#include "starlist.h"
#include "VBMicrolensingLibrary.h"

#ifndef OBSSEQUENCESTRUCT
struct obssequence{
  int field;
  int nstack;
  double texp;
};
#define OBSSEQUENCESTRUCT
#endif

#ifndef OBSTRYSTRUCT
struct obsfilekeywords{
  double latitude;
  double longitude;
  double altitude;
  int finalidxnights;
  int nfields; /*NUMBER OF FIELDS FROM .CONFIG FILE */
  double readohead;
  int nepochs;
  string name;
  int npixx,npixy;
  double pixelsize;
  double collectingarea,primary,blockage;
  int space;
  double Aseen;   /*Area of sky over which events are seen by observatory*/
  double Aoccured; /*Area of sky over which events occured*/
  int Nseen; /*Number of events seen by observatory*/
  int Noccured; /*Number of events over entire simulated area*/
  int filter;
  int sequence_length;
  //int same_sequence;
  image im; //make sure observatory with the largest required image comes first
  image ref; //reference image for difference imaging
  double mintexp;
  int photcode; //type of photometry used

  //parameters for constructing the reference image
  double reftexp;
  double refnstack;

  //backgrounds
  zodiacalLight zodi;
  double constbackground;
  double skybackground;
  double extcoeff;
  double moonavoid;
  double altlimit;

  //orbit
  vector<orbitalElements> orbit;

  struct obssequence* sequence;

  vector<double> epoch;
  //double* weatherSequence;
  vector<double> weatherSequence;
  vector<int> field;
  vector<int> weather;
  vector<double> exptime;
  vector<int> nstack;
  vector<double> jd;
  vector<double> lambda;  //ecliptic coordinate lambda of field centre
  vector<double> beta; //ecliptic coordinate beta of field centre
  vector<double> lambdasun; //ecliptic coordinate lambda the sun
  vector<double> zodiflux; //zodiacal background flux in units of mag20 per sq "

  string weatherProfile;
  string observationSequence;
  string detector;
  string throughput;
  string orbitcode; //codification of the orbit or filename


  //double sunriseset[NUM_SIM_DAYS+4][2];
  vector<vector<double> > sunriseset;

  obsfilekeywords()
  {
    sequence = new struct obssequence[MAX_SEQUENCE_LENGTH];
    //weatherSequence = new double[4*(NUM_SIM_DAYS+1)];

    //weatherProfile = new char[1000];
    //fieldCentreFile = new char[1000];
    //observationSequence = new char[1000];
    //detector = new char[1000];
    //throughput = new char[1000];
    //orbitcode = new char[1000]; 
  };

  ~obsfilekeywords()
  {
    delete[] sequence;
    //delete[] weatherSequence;

    //delete[] weatherProfile;
    //delete[] fieldCentreFile;
    //delete[] observationSequence;
    //delete[] detector;
    //delete[] throughput;
    //delete[] orbitcode;
  };

};
#define OBSTRYSTRUCT
#endif

#ifndef PARAMFILESTRUCT
struct filekeywords{
  
  long Seed;
  int setseedtoclock;
  double simulation_zerotime;
  int NUM_SIM_DAYS;
  int numobservatories;
  string run_name;
  long niter;
  int principle_observatory;
  double outputLightcurve; //probability of outputting a lightcurve
  int sourcecolours;
  int lenscolours;
  int Nfilters;
  double Amin;
  double large_psf_mag;
  int outputImages;
  int prettypic;
  int prettypicDimX,prettypicDimY;
  double minChiSquared; //minimum value of chi^2 for event to be interesting
  int outputOnErr;
  int outputOnDet;
  int outputOnAll;
  vector<int> validFields;
  int lenslight;
  double pllxMultiplyer; //Adjust the strength of parallax - will usually choose 0 (off) or 1 (normal)
  int verbosity;
  int choosefield; //The field number 
  int instance; //The subrun number
  int identicalSequence; //reuse the lightcurve calculations with different bands
  double u0max;
  int SUBRUNSIZE;  
  double LC_GEN; // choose between 0 (old lc generator) and 1 (Bozza lc generator)
  double LD_GAMMA; //limb darkening coefficient used in lc-gen
// A switch for appending uniform error scalings to find DeltaChi2 and n3sig cuts
  double vbm_tol, vbm_reltol;
  
  int error_scaling;
  int parameterization; //0=standard, 1=croin

  int multiple_sources;
  int multiple_lenses;
  int num_lens_max;
  int sourceOrbitalMotion;
  int lensOrbitalMotion;

  int astrometry_on;  // Enable astrometry calculations/output
  double astrometry_error_floor_mas; // Systematic astrometric floor (mas)

  int skip_magnification;
  
  long* seed;

  double alltime;
  double lctime;
  double phottime;

  double lc_timeout;
  double vbm_timeout_root_solver;
  double vbm_timeout_magnification;
  double vbm_timeout_parallax;
  double vbm_timeout_critical_curves;
  double vbm_timeout_astrometry;
  int vbm_timeout_check_interval;
  int exit_on_vbm_error;
  int vbm_fisher_error_mode; // VBM_FISHER_ERROR_MODE: 0 discard, 1 NaN errors, 2 drop epochs, 3 interpolate
  int allow_random_stub;
  
  string pathdir;
  string pathfile;
  string basedir;
  string starsdir;
  /*string scriptdir;
  string paramdir;
  string srcdir;
  string paramfiledir;
  string observdic;
  string weatherdir;*/
  string obsdir;
  string obslist;
  string weatherprofiledir;
  string random_seed;
  string simulation_zerotimeSTR;
  string starfielddir; 
  string starfieldlist; 
  string sourcedir; 
  string sourcelist; 
  string lensdir; 
  string lenslist; 
  string planetdir;
  string planetroot;
  string outputdir;
  string obsgroupstr;

  double avgl, avgb;
 

  /* filekeywords()
  {
    pathdir = new char[1000];
    pathfile = new char[1000];
    //basedir= new char[1000]; //do not alloc, it will be handled by std::getenv
    starsdir= new char[1000];
    obsdir = new char[1000];
    obslist = new char[1000];
    weatherprofiledir = new char[1000];
    random_seed = new char[1000];
    simulation_zerotimeSTR = new char[1000];
    starfielddir = new char[1000];
    starfieldlist = new char[1000];
    sourcedir = new char[1000];
    sourcelist = new char[1000];
    lensdir = new char[1000];
    lenslist = new char[1000];
    planetdir = new char[1000];
    planetroot = new char[100];
    outputdir = new char[1000];
    obsgroupstr = new char[1000];
  };
  
  ~filekeywords()
  {
    delete[] pathdir;
    delete[] pathfile;
    //delete[] basedir; //do not delete, it holds pointer to return of getenv
    delete[] starsdir;
    delete[] obsdir;
    delete[] obslist;
    delete[] weatherprofiledir;
    delete[] random_seed;
    delete[] simulation_zerotimeSTR;
    delete[] starfielddir;
    delete[] starfieldlist;
    delete[] sourcedir; 
    delete[] sourcelist; 
    delete[] lensdir; 
    delete[] lenslist; 
    delete[] planetdir;
    delete[] planetroot;
    delete[] outputdir;
    delete[] obsgroupstr;
    };*/
};
#define PARAMFILESTRUCT
#endif

#ifndef MAGSTRUCT
class magnitudes
{
 private:

 public:
  vector<double> m;

  magnitudes(int n=0)
    {
      m.resize(n);
    }
};
#define MAGSTRUCT
#endif

#ifndef FITTED
struct fittedparams{
  double umin;
  double t0;
  double tE;
  double Fu[MAX_NUM_OBSERVATORIES];
  double Fl[MAX_NUM_OBSERVATORIES];
  double chisqvec[MAX_NUM_OBSERVATORIES];
  double chisq;
  double rS,ld1;
  double piEN, piEE;
  //vector<parallax> pllx;
};
#define FITTED
#endif

#ifndef EVENTSTRUCT
struct event{

  int source, lens;
  int nsrc, nlens, nplanets, ncatalog_planets;
  vector<int> scompanions, lcompanions;
  vector<double> scomp_rs, scomp_s, scomp_alpha, scomp_phase, scomp_q;
  vector<double> scomp_a, scomp_e, scomp_I, scomp_L0, scomp_w, scomp_O, scomp_dL; //orbital elements
  vector<vector<double> > scomp_fsofs1;  // flux of the companion relative to the primary at each epoch, for each filter, for the sources
  vector<double> lcomp_s, lcomp_q, lcomp_phase;
  vector<double> lcomp_a, lcomp_e, lcomp_I, lcomp_L0, lcomp_w, lcomp_O, lcomp_dL, lcomp_mass, lcomp_period; //orbital elements
  vector<double> p_mass, p_a, p_e, p_I, p_L0, p_w, p_O, p_dL, p_orbtype, p_period, p_q, p_s0, p_x0, p_y0, p_z0, p_dsdt, p_dalphadt, p_dxdt, p_dydt, p_dzdt;
  vector<double> m0; // magnitude zero point for the event, such that baeline flux = 1.0, for each filter
  int moons;
  int circumbinary;
  int distantbinary;
  int mixedbinary;

  //double ljoint_thE, ljoint_tE, ljoint_rE;
  double qsum;
  int field;
  int id;
  //microlensing paramters
  double tref; //Reference time for parallax
  double u0, alpha, t0, tcroin, ucroin, rcroin, tE_h, tE_r, rE, thE, piE, piEN, piEE, rs, murel, murel_l, murel_b, vt, gamma;
  propermotionframe pm_lens;
  propermotionframe pm_source;
  //weights
  //double t0croin, rcroin, u0croin;
  double umin;
  double u0max, t0range, weight_scale, raww, w;
  double l, b, ra, dec; //positions
  //vector<double> smag, lmag; //source and lens magnitudes
  vector<double> params; //other, non-intrinsic parameters
  vector<string> paramsHeader;
  // Flag array for which observatory sees the event in which field
  //int isseenby[MAX_NUM_OBSERVATORIES][MAX_NUM_FIELDS]; 
  //fraction of total flux contrib by source
  double fs[MAX_NUM_OBSERVATORIES];     
  int nepochs;                            /*TOTAL NUMBER OF EPOCHS */
  int nepochsvec[MAX_NUM_OBSERVATORIES+1];    /*CUMULATIVE SUM OF EPOCHS*/
  int numobservatories;
  vector<struct fittedparams> PSPL;
  vector<struct fittedparams> FSPL;
  vector<int> flag_needFS;
  int lcerror;    //lightcurve generation flag
  int fisherror;  //fisher matrix calculation error
  int deterror;   //detection criteria error flag
  int vbm_error_category; // VBMicrolensing::LastError category cast to int
  string vbm_error_source;
  string vbm_error_message;
  int detected;   //flag denoting whether event is detected
  VBMicrolensing* vbm;

  int currentgroup;
  vector<vector<int> > obsgroups; //groups of observatories for fisher matrix calculations
  vector<string> obsgroupoutput; //Output generated for each observation group
  vector<string> obsgroupoutputheader; //The names of columns in the obsgroup output

  int allsat;
  int allsatobs[MAX_NUM_OBSERVATORIES];
  double baselineFlux[MAX_NUM_OBSERVATORIES];
  vector<int> flatlc;
  vector<double> flatchi2;
  double Amax;  //maximum measured magnification
  int peakpoint; //the epoch number of the peak point
  int outputthis;
  vector<int> nimageflag;

  //parallax
  //parallax pllx[MAX_NUM_OBSERVATORIES];
  vector<parallax> pllx;

  //scale factors
  double scale_factor_300;
  double scale_factor_n3sig3;
  double scale_factor_n3sig6;

  //x and y position of the source in the image 
  int xsub[MAX_NUM_OBSERVATORIES]; //in sub pixel coordinates
  int ysub[MAX_NUM_OBSERVATORIES]; 
  int xpix[MAX_NUM_OBSERVATORIES]; //in pixel coordinates
  int ypix[MAX_NUM_OBSERVATORIES];   
  
  vector<double> epoch;
  //vector<int> jdepoch; //points back to the point in World[obsidx].jd that corresponds to this epoch
  vector<vector<double> > jdtimes; //an array of the JD times for each observatory
  vector<double> alt;
  vector<int> obsidx;
  vector<int> nstack;
  vector<double> texp;
  vector<double> moonObjDist;
  vector<double> deltaVmoon;
  vector<double> Atrue;
  vector<double> Atrueerr;
  vector<double> Aobs;
  vector<double> Aerr;
  vector<double> Afit;
  vector<bool> nosat;      /*Is point unsaturated? */
  vector<double> backmag;
  vector<double> dF;
  vector<int> fisher_fail_mask;      // per epoch: bit p = parameter p's derivative failed in VBM; bit 30 = flux terms
  vector<bool> fisher_epoch_dropped; // per epoch: left out of the Fisher sum after a VBM failure
  vector<double> dF_debug;
  vector<double> dF_diff;
  vector<double> xs; //source position
  vector<double> ys;
  vector<double> xs2; //source position
  vector<double> ys2;
  vector<vector<double> > xsrc, ysrc, mu_src;
  vector<double> upeak, tpeak;
  vector<vector<int> > nimages;
  vector<double> xl1; //lens 1 position
  vector<double> yl1;
  vector<double> xl2; //lens 2 position
  vector<double> yl2;
  vector<vector<double> > xlens, ylens;

  // Astrometry stage diagnostics (event frame, theta_E)
  // omLightcurveGenerator.cpp
  vector<double> xc_srcs_only;  // blended apparent source centroid (without lens light contribution), in theta E units
  vector<double> yc_srcs_only;
  vector<double> xc_src_lens;  // blended apparent source centroid (with lens light contribution), in theta E units
  vector<double> yc_src_lens;
  vector<vector<double> > astrox1_raw;  // raw vbm frame outputs (per source), in theta E units
  vector<vector<double> > astrox2_raw;
  vector<vector<double> > astrox_raw;  // vbm frame outputs converted to event_frame astrometric shifts (per source), in theta E units
  vector<vector<double> > astroy_raw;
  vector<double> src_flux_total; // total source flux (for calculating blended centroid), in units of the unmagnified source flux
  // photometry.cpp
  vector<double> lambda_noiseless_deg; // absolute blended apparent source centroid in ecliptic coordinates, in degrees
  vector<double> beta_noiseless_deg;

  // Public sky astrometry products (degrees / mas)
  // photometry.cpp
  vector<double> ra_noiseless_deg;  // absolute blended apparent source centroid in RA/Dec, in degrees
  vector<double> dec_noiseless_deg;
  vector<double> ra_measured_deg;  // added measurement noise, in the tangent plane, in degrees
  vector<double> dec_measured_deg;  // added measurement noise in degrees
  vector<double> sigma_ast_mas;  // symmetric tangent plane astrometric error (1-sigma), in mas
  vector<double> ra_err_deg;  // RA error component in degrees on the celestial sphere
  vector<double> dec_err_deg;  //dec error component in degrees
  // omLightcurveGenerator.cpp
  string VBM_function;
  

  vector<double> data; //generic data to be output
  vector<string> dataheader;
  vector<starlist> sl;
  vector<double> vbm_rootaccuracy;
  vector<double> vbm_squarecheck;
  vector<double> vbm_therr;
};
#define EVENTSTRUCT
#endif

#ifndef SL_CAT
struct slcat
{
  int field;
  int start;
  int end;
  double l;
  double b;
  double dl;
  double db;
  vector<string> datakey;
  unordered_map<string, int> datadict;
  vector<vector<double> > data;
  vector<string> magkey;
  unordered_map<string, int> magdict;
  vector<vector<double> > mags;

  //The meanings of each of the input and output columns
  //Commenting out those that aren't used
  int MUL = 0;
  int MUB = 1;
  int VR = 2;
  int UU = 3;
  int VV = 4;
  int WW = 5;
  //int MV = 6;
  //int CL = 7;
  //int TYP = 8;
  int TEFF = 9;
  int LOGG = 10;
  //int AGE = 11;
  int MASS = 12;
  int MBOL = 13;
  int RADIUS = 14;
  //int FEH = 15;
  int LL = 16;
  int BB = 17;
  int RA = 18;
  int DEC = 19;
  int DIST = 20;
  int XX = 21;
  int YY = 22;
  int ZZ = 23;
  //int AV = 24;
  //int HEFE = 25;

  //         J     R-H     I-H     J-H           mul     mub        Vr    UU      VV      WW      Mv  CL Typ  Teff  logg Age Mass Mbol Radius [Fe/H]  l(deg)      b(deg)   RA2000.0     DEC2000.0       Dist   x(kpc)  y(kpc)  z(kpc)  Av [alpha/Fe]

  slcat()
    {
      //      start = vector<int>(MAX_STARFIELDS,-1);
      //    end = vector<int>(MAX_STARFIELDS,-1);
      //    l = vector<double>(MAX_STARFIELDS,0);
      //    b = vector<double>(MAX_STARFIELDS,0);
      //    dl = vector<double>(MAX_STARFIELDS,0);
      //    db = vector<double>(MAX_STARFIELDS,0); 

  };

  ~slcat()
  {
  
  };
};
#define SL_CAT
#endif

#ifndef PLANET_STUFF

struct planetdata
{
  vector<vector<double> > data; //this will replace pcat
  vector<string> header;
};

#define PLANET_STUFF
#endif

#ifndef P_CAT
struct pcat
{
  vector<double> data;

  pcat(vector<double>* d, int size)
  {
    data.resize(size);
    for(int i=0;i<int(d->size());i++)
      data[i] = (*d)[i];
  };
};
#define P_CAT
#endif
