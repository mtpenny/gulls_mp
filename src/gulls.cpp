#include<vector>

#include "gulls.h"
#include<iostream>
#include<fstream>
#include<sstream>
#include<ctime>
#include<exception>
#include<sys/timeb.h>
#include "VBMicrolensingLibrary.h"
#include "random_backend.h"

using namespace std;


//char input_filename[1000];        /* FILE HANDLING */
//char output_filename[1000];
//char log_filename[1000];
//char eventprefix[1000];
//char instance[100];

string input_filename;        /* FILE HANDLING */
string output_filename;
string log_filename;
string eventprefix;
string instance;

FILE *infile_ptr;                  
ofstream outfile_ptr;
ofstream logfile_ptr;

char str[1100];

struct filekeywords Paramfile;
struct obsfilekeywords* World;
struct event Event;
//struct galaxy Galaxy;
struct slcat Sources;
struct slcat Lenses;
//vector<struct pcat> Planets;
struct planetdata Planets;

//stored list of stellar magnitues
//starfield[besancon field number][level number][star number][band]
vector<vector<vector<double> > >* starfield;
vector<double>* starfieldData;

VBMicrolensing VBM;

int idx;
time_t st,ft,st1; 

struct timeb mtime;

long var = -1;
long *idum;
int ind;

static void usage(int status) {
  fprintf(stderr, "Usage: gulls  -i <infile> -s <instance> {-f <field>} {-d}\n");
  exit(status);
}

static int timeout_exit_code(VBMTimeoutError::TimeoutCategory category) {
  switch (category) {
  case VBMTimeoutError::TimeoutCategory::RootSolver:
    return 41;
  case VBMTimeoutError::TimeoutCategory::Magnification:
    return 42;
  case VBMTimeoutError::TimeoutCategory::Parallax:
    return 43;
  case VBMTimeoutError::TimeoutCategory::CriticalCurves:
    return 44;
  case VBMTimeoutError::TimeoutCategory::Astrometry:
    return 45;
  case VBMTimeoutError::TimeoutCategory::Unknown:
  default:
    return 40;
  }
}

static VBMTimeoutError::TimeoutCategory timeout_category_from_code(int category_code) {
  switch (category_code) {
  case static_cast<int>(VBMTimeoutError::TimeoutCategory::RootSolver):
    return VBMTimeoutError::TimeoutCategory::RootSolver;
  case static_cast<int>(VBMTimeoutError::TimeoutCategory::Magnification):
    return VBMTimeoutError::TimeoutCategory::Magnification;
  case static_cast<int>(VBMTimeoutError::TimeoutCategory::Parallax):
    return VBMTimeoutError::TimeoutCategory::Parallax;
  case static_cast<int>(VBMTimeoutError::TimeoutCategory::CriticalCurves):
    return VBMTimeoutError::TimeoutCategory::CriticalCurves;
  case static_cast<int>(VBMTimeoutError::TimeoutCategory::Astrometry):
    return VBMTimeoutError::TimeoutCategory::Astrometry;
  case static_cast<int>(VBMTimeoutError::TimeoutCategory::Unknown):
  default:
    return VBMTimeoutError::TimeoutCategory::Unknown;
  }
}

static bool has_vbm_event_error(const struct event& event) {
  return !event.vbm_error_message.empty();
}

// Log the epochs where VBM failed in the Fisher derivatives and what
// VBM_FISHER_ERROR_MODE did with them, so the analysis can apply its own cut.
static void log_fisher_vbm_errors(int event_idx, const struct event& Event, int mode) {
  if(!logfile_ptr.is_open()) return;
  int nfailed = 0, ndropped = 0;
  ostringstream epochs;
  epochs.precision(10);
  for(int i=0; i<int(Event.fisher_fail_mask.size()); i++)
    {
      if(!Event.fisher_fail_mask[i]) continue;
      nfailed++;
      const bool dropped = Event.fisher_epoch_dropped[i];
      if(dropped) ndropped++;
      const char* action = (mode == 2 || mode == 3) ? (dropped ? "dropped" : "filled") : "failed";
      epochs << " " << i << ":" << Event.epoch[i] << ":" << action;
    }
  const char* outcome =
    mode == 0 ? "event discarded" :
    mode == 1 ? "event kept, Fisher errors set to NaN" :
    mode == 2 ? "failed epochs dropped from the Fisher sum" :
                "failed epochs filled from neighbours where allowed, otherwise dropped";
  logfile_ptr << "Event " << event_idx << ": VBM error in Fisher derivatives at " << nfailed
              << " of " << Event.nepochs << " epochs (VBM_FISHER_ERROR_MODE=" << mode << ": "
              << outcome << "; " << ndropped << " dropped, "
              << ((mode == 3) ? nfailed - ndropped : 0) << " filled)" << endl;
  logfile_ptr << "First VBM error: " << Event.vbm_error_message << endl;
  logfile_ptr << "Timeout category: " << VBMTimeoutError::CategoryName(timeout_category_from_code(Event.vbm_error_category)) << endl;
  if(!Event.vbm_error_source.empty())
    logfile_ptr << "Timeout source: " << Event.vbm_error_source << endl;
  logfile_ptr << "Fisher failed epochs (index:time:action):" << epochs.str() << endl;
  logfile_ptr.flush();
}

// EXIT_ON_VBM_ERROR=1: report the event's VBM error and return the exit code.
static int fatal_vbm_event_error(int event_idx, const struct event& Event) {
  const VBMTimeoutError::TimeoutCategory timeout_category =
    timeout_category_from_code(Event.vbm_error_category);
  const int exit_code = timeout_exit_code(timeout_category);
  cerr << "FATAL: Event " << event_idx << " encountered VBM error and EXIT_ON_VBM_ERROR=1" << endl;
  cerr << "VBM error message: " << Event.vbm_error_message << endl;
  cerr << "Timeout category: " << VBMTimeoutError::CategoryName(timeout_category) << endl;
  if(!Event.vbm_error_source.empty())
    {
      cerr << "Timeout source: " << Event.vbm_error_source << endl;
    }
  if(logfile_ptr.is_open())
    {
      logfile_ptr << "FATAL: Event " << event_idx << " encountered VBM error and EXIT_ON_VBM_ERROR=1" << endl;
      logfile_ptr << "VBM error message: " << Event.vbm_error_message << endl;
      logfile_ptr << "Timeout category: " << VBMTimeoutError::CategoryName(timeout_category) << endl;
      if(!Event.vbm_error_source.empty())
        {
          logfile_ptr << "Timeout source: " << Event.vbm_error_source << endl;
        }
      logfile_ptr.flush();
    }
  return exit_code;
}

int main(int argc, char *argv[]){                   /* BEGIN MAIN */
  try {

  //set up program timers
  Paramfile.alltime=0;
  Paramfile.lctime=0;
  Paramfile.phottime=0;

  double tbuildevent=0, ttimesequencer=0, tdetcuts=0, tio=0, tgeneration=0, phottime=0;
  timespec allstart, allend;
  timespec tstart, tend;
  long nsec;
  clock_gettime(CLOCK_REALTIME,&allstart);

  if (argc < 3) usage(0);

  World = new struct obsfilekeywords[MAX_NUM_OBSERVATORIES];
  starfield = new vector<vector<vector<double> > >();
  starfieldData = new vector<double>();
  /*  Event = new struct event;
  Galaxy = new struct galaxy;
  Paramfile = new struct filekeywords;*/

  int debug=0;
  Paramfile.verbosity=0;

  int option;

  int field=-1;

  //system("clear");
  printf("\n\n\n\ngulls v2.0.0\n");  printf("October 2025 \n\n");
  st=time(0); st1=st;
  printf("Execution begins: %s\n",ctime(&st));

  /* Parse command line options */

  while((option = getopt(argc, argv, "i:s:f:d")) != EOF)
    {
      switch(option)
	{
	  
	case 'i' :
	  input_filename = string(optarg);
	  break;
      
	case 's' :
	  instance = string(optarg);
	  break;

	case 'd' :
	  debug=1;
	  Paramfile.verbosity++;
	  break;

	case 'f' :
	  field = atoi(optarg);
	  break;


	default :
	  printf("Error parsing command line arguments\n");
	  exit(1);
	}
    }

  Paramfile.choosefield = field;
  Paramfile.instance = stoi(instance);

  infile_ptr = fopen(input_filename.c_str(),"r");
  if (infile_ptr == NULL)
    {
      sprintf(str,"Unable to open input file: %s",input_filename.c_str());
      fmtline(str,WIDTH,"FAILED");
      exit(1);
    }
  else 
    {
      sprintf(str,"Input file: %s",input_filename.c_str());
      fmtline(str,WIDTH,"READY");
    }

  if(Paramfile.verbosity) {printf("readParamfile\n"); fflush(stdout);}
  readParamfile(input_filename, &Paramfile);
  string executable_name(argv[0]);
  const size_t executable_separator = executable_name.find_last_of("/\\");
  if(executable_separator != string::npos)
    executable_name.erase(0, executable_separator + 1);
  // Fisher derivatives use fixed projected lens geometry at tref; general
  // simulations may still request live orbital motion.
  if(executable_name == "gullsFish.x" && Paramfile.lensOrbitalMotion != 0)
    {
      cerr << "FATAL: gullsFish.x requires LENS_ORBITAL_MOTION=0. "
           << "Fisher uses fixed projected lens geometry at tref; "
           << "set LENS_ORBITAL_MOTION=0 to run." << endl;
      return EXIT_FAILURE;
    }
  if(gulls_random_is_stub() && !Paramfile.allow_random_stub)
    {
      cerr << "FATAL: Random backend '" << gulls_random_backend_name() << "' is a CI/testing stub." << endl;
      cerr << "Set ALLOW_RANDOM_STUB=1 in the parameter file only for intentional stub runs." << endl;
      cerr << "Aborting to protect science runs." << endl;
      return EXIT_FAILURE;
    }
  if(field<0)
    {
      output_filename = Paramfile.outputdir + Paramfile.run_name + string("_") + instance + string(".out"); //Create simulation output filename
      log_filename = Paramfile.outputdir + Paramfile.run_name + string("_") + instance + string(".log"); //Create simulation log filename
      //sprintf(output_filename, "%s%s_%s.out", Paramfile.outputdir, Paramfile.run_name, instance);
      //sprintf(log_filename, "%s%s_%s.log", Paramfile.outputdir, Paramfile.run_name, instance);
    }
  else
    {
      output_filename = Paramfile.outputdir + Paramfile.run_name + string("_") + instance + string("_") + to_string(field) + string(".out"); //Create simulation output filename
      log_filename = Paramfile.outputdir + Paramfile.run_name + string("_") + instance + string("_") + to_string(field) + string(".log"); //Create simulation log filename
      //sprintf(output_filename, "%s%s_%s_%d.out", Paramfile.outputdir, Paramfile.run_name, instance,field);   /* Create simulation output filename */
      //sprintf(log_filename, "%s%s_%s_%d.log", Paramfile.outputdir, Paramfile.run_name, instance,field);   /* Create simulation log filename */
    }

  outfile_ptr.open(output_filename.c_str());
  logfile_ptr.open(log_filename.c_str());


  if (!outfile_ptr)
    {
      sprintf(str,"Unable to open output file: %s",output_filename.c_str());
      fmtline(str,2*WIDTH,"FAILED");
      exit(1);
    }
  else 
    {
      sprintf(str,"Output file: %s",output_filename.c_str());
      fmtline(str,2*WIDTH,"READY");
    }

  if (!logfile_ptr)
    {
      sprintf(str,"Unable to open output file: %s",log_filename.c_str());
      fmtline(str,2*WIDTH,"FAILED");
      exit(1);
    }
  else 
    {
      sprintf(str,"Log file: %s",log_filename.c_str());
      fmtline(str,2*WIDTH,"READY");
    }


  char spftmp[512];
  sprintf(spftmp,"%ssrc/ESPL.tbl",Paramfile.basedir.c_str());
  cout << "Loading VBMicrolening ESPL table " << spftmp << endl;
  VBM.LoadESPLTable(spftmp); // Load the pre-calculated table (you only have to do this once)
// The ESPL.dat file is located inside the data folder; copy it to your directory.
  cout << "After LoadESPLTable(): ESPL loaded? "
       << (!VBM.ESPLoff ? "yes" : "no")
       << endl;  
  // bail out if ESPL isn’t loaded
  if (VBM.ESPLoff) {
      cerr << "FATAL: ESPL table failed to load—exiting.\n";
      exit(EXIT_FAILURE);
  }
  VBM.Tol=Paramfile.vbm_tol;
  VBM.RelTol=Paramfile.vbm_reltol;
  {
    VBMicrolensing::TimeoutConfig timeout_cfg;
    timeout_cfg.root_solver_seconds = Paramfile.vbm_timeout_root_solver;
    timeout_cfg.magnification_seconds = Paramfile.vbm_timeout_magnification;
    timeout_cfg.parallax_seconds = Paramfile.vbm_timeout_parallax;
    timeout_cfg.critical_curves_seconds = Paramfile.vbm_timeout_critical_curves;
    timeout_cfg.astrometry_seconds = Paramfile.vbm_timeout_astrometry;
    timeout_cfg.check_interval = Paramfile.vbm_timeout_check_interval;
    VBM.SetTimeouts(timeout_cfg);
    // Use VBM package-level timeout handling (no caller-side timeout catch required).
    VBM.SetErrorPolicy(VBMicrolensing::ErrorPolicy::ReturnNaN);
  }
  Event.vbm = &VBM;
  /* Initialise and warmup random number generator */
  idum = &var;        
  Paramfile.seed = &var;

  if(Paramfile.setseedtoclock==1)
    {
      ftime(&mtime);
      var = -(long(mtime.time)*1000 + mtime.millitm + 14631*stoi(instance)); 
      sprintf(str,"Random seed: %ld",-var);
      fmtline(str,WIDTH,"CPU CLOCK");
    }
  else
    {
      var = Paramfile.Seed;
      sprintf(str,"Random seed: %ld",var);
      fmtline(str,WIDTH,"PARAMFILE");
    }

  ran2(idum);
  var = -var;
  gasdev(idum);

  /* Warmup random number generator */
  for (ind=0;ind<100;ind++)
    {
      ran2(idum);
      gasdev(idum);
    }

  fflush(stdout);

  //Moved buildWorld from here to later
  

  clock_gettime(CLOCK_REALTIME,&tstart);

  //Read in starfields
  if(Paramfile.verbosity) {printf("readStarfields\n"); fflush(stdout);}
  if(readStarfields(field, &Paramfile, starfield, starfieldData)==0)
    {
      sprintf(str,"Error reading starfields. Exiting.");
      fmtline(str,WIDTH,"FATAL");
      exit(1);
    }
  if(Paramfile.verbosity) {printf("Starfields read\n"); fflush(stdout);}


  //Read in Sources
  if(Paramfile.verbosity) {printf("readSources\n"); fflush(stdout);}
  if(readSLList(field,true,&Paramfile, &Sources)==0)
    {
      sprintf(str,"Error reading sources. Exiting.");
      fmtline(str,WIDTH,"FATAL");
      exit(1);
    }
  if(Paramfile.verbosity) {printf("Sources read\n"); fflush(stdout);}
  
  //Read in Lenses
  if(Paramfile.verbosity) {printf("readLenses\n"); fflush(stdout);}
  if(readSLList(field,false,&Paramfile, &Lenses)==0)
    {
      sprintf(str,"Error reading lenses. Exiting.");
      fmtline(str,WIDTH,"FATAL");
      exit(1);
    }
  if(Paramfile.verbosity) {printf("Lenses read\n"); fflush(stdout);}

  //get a list of all available fields
  if(getValidFields(&Paramfile, &Sources, &Lenses, starfieldData)==0)
    {
      cerr << "Error: No valid fields were loaded" << endl;
	  cerr << "   Often this error is caused by an incorrect value in the NFILTERS value in the parameter file" << endl;
      exit(1);
    }

  cout <<  Paramfile.validFields.size() << " fields read: " << Sources.end << " sources, " << Lenses.end << " lenses" << endl;

  //Read in the planets
  if(Paramfile.verbosity) {printf("readPlanets\n"); fflush(stdout);}
  if(readPlanets(&Paramfile, &Planets, instance, field)==0)
    {
      sprintf(str,"Error reading planets. Exiting.");
      fmtline(str,WIDTH,"FATAL");
      exit(1);
    }

  /* This function creates the world of telescopes */
  if(Paramfile.verbosity) {printf("buildWorld\n"); fflush(stdout);}
  clock_gettime(CLOCK_REALTIME,&tstart);
  buildWorld(&Paramfile, World,idum,logfile_ptr);
  clock_gettime(CLOCK_REALTIME,&tend);
  nsec = tend.tv_nsec - tstart.tv_nsec;
  cout << "Buildworld: " <<  double((tend.tv_sec - tstart.tv_sec) - (nsec<0?1:0)) + double(nsec<0?nsec+1000000000:nsec)*1.0e-9 << " sec" << endl;
  
  if(Paramfile.verbosity) {printf("world built\n"); fflush(stdout);}

  //Output the filter names that the observatories are using as a
  for(int obsidx=0; obsidx<Paramfile.numobservatories; obsidx++)
    {
      cout << "Observatory " << obsidx << " (" << World[obsidx].name << ") filter " << World[obsidx].filter << ": " << Sources.magkey[World[obsidx].filter] << endl;
    }


  fflush(stdout);

  
  clock_gettime(CLOCK_REALTIME,&tend);
  nsec = tend.tv_nsec - tstart.tv_nsec;
  tio += double((tend.tv_sec - tstart.tv_sec) - (nsec<0?1:0))
    + double(nsec<0?nsec+1000000000:nsec)*1.0e-9;
      



  
  if(Paramfile.verbosity) {printf("about to start - for each galaxy model event\n");
    fflush(stdout);}

  bool out_header_written = false;
  /* For every Galaxy model event */
  for(idx=0; idx<int(Planets.data.size()); idx++)
    {
      cout << string(80,'#') << endl;
      cout << string(80,'#') << endl;
      cout << string(80,'#') << endl;
      cout << "Starting event " << idx << endl;
      
      /* Read in event parameters */
      if(Paramfile.verbosity) {printf("buildEvent\n"); fflush(stdout);}
      clock_gettime(CLOCK_REALTIME,&tstart);
      buildEvent(&Event, World, starfield, starfieldData,  
				 &Paramfile, &Sources, &Lenses, idx, idum);
    
      //getPlanetvals(&Event, World, &Paramfile, &Sources, &Lenses, &Planets);
      clock_gettime(CLOCK_REALTIME,&tend);
      nsec = tend.tv_nsec - tstart.tv_nsec;
      tbuildevent += double((tend.tv_sec - tstart.tv_sec) - (nsec<0?1:0))
		+ double(nsec<0?nsec+1000000000:nsec)*1.0e-9; 
      if(Paramfile.verbosity) {printf("Event built\n"); fflush(stdout);}

      /* Compute the observation epochs */ 
      if(Paramfile.verbosity) {printf("timeSequencer\n"); fflush(stdout);}
      clock_gettime(CLOCK_REALTIME,&tstart);
      timeSequencer(World, &Event, &Paramfile, &Sources, &Lenses);
      if(Paramfile.verbosity) {printf("getPlanetvals\n"); fflush(stdout);}
      getPlanetvals(&Event, World, &Paramfile, &Sources, &Lenses, &Planets); //Moved here to minimize parallax computations
      if(Paramfile.verbosity) {printf("setupParallax\n"); fflush(stdout);}
      setupParallax(&Paramfile, World, &Event, &Sources, &Lenses);
      clock_gettime(CLOCK_REALTIME,&tend);
      nsec = tend.tv_nsec - tstart.tv_nsec;
      ttimesequencer += double((tend.tv_sec - tstart.tv_sec) - (nsec<0?1:0))
        + double(nsec<0?nsec+1000000000:nsec)*1.0e-9;  
      if(Paramfile.verbosity) {printf("time sequenced\n"); fflush(stdout);}
 
      /* Generate lightcurve */
      if(Paramfile.verbosity) {printf("lightcurveGenerator\n"); fflush(stdout);}
      clock_gettime(CLOCK_REALTIME,&tstart);
      lightcurveGenerator(&Paramfile, &Event, World, &Sources, &Lenses,logfile_ptr);
      clock_gettime(CLOCK_REALTIME,&tend);
      nsec = tend.tv_nsec - tstart.tv_nsec;
      tgeneration += double((tend.tv_sec - tstart.tv_sec) - (nsec<0?1:0))
        + double(nsec<0?nsec+1000000000:nsec)*1.0e-9;  
      if(Paramfile.verbosity) {printf("lightcurve generated\n"); fflush(stdout);}

      if(Paramfile.exit_on_vbm_error && has_vbm_event_error(Event))
        return fatal_vbm_event_error(idx, Event);

      // Any non-zero lcerror means downstream photometry/output should not run.
      // These stages assume valid magnification vectors.
      const bool lightcurve_failed = (Event.lcerror != 0);

      if(!lightcurve_failed)
        {
          /* Perform photometry */
          if(Paramfile.verbosity) {printf("photometry\n"); fflush(stdout);}
          clock_gettime(CLOCK_REALTIME,&tstart);
          photometry(&Paramfile, &Event, World, &Sources, &Lenses, logfile_ptr);
          clock_gettime(CLOCK_REALTIME,&tend);
          nsec = tend.tv_nsec - tstart.tv_nsec;
          phottime += double((tend.tv_sec - tstart.tv_sec) - (nsec<0?1:0))
            + double(nsec<0?nsec+1000000000:nsec)*1.0e-9;

          //Did we detect what we are interested in?
          if(Paramfile.verbosity) {printf("detectionCriteria\n"); fflush(stdout);}
          clock_gettime(CLOCK_REALTIME,&tstart);
          detectionCuts(&Paramfile, &Event, World, &Sources, &Lenses);
          clock_gettime(CLOCK_REALTIME,&tend);
          nsec = tend.tv_nsec - tstart.tv_nsec;
          tdetcuts += double((tend.tv_sec - tstart.tv_sec) - (nsec<0?1:0))
            + double(nsec<0?nsec+1000000000:nsec)*1.0e-9; 
          if(Paramfile.verbosity) {printf("detection criteria applied\n"); fflush(stdout);}

          // gullsFish calls VBM again in detectionCuts (Fisher derivatives).
          // detectionCuts only runs when the lightcurve succeeded, so any VBM
          // error here is new. EXIT_ON_VBM_ERROR=1 stops the run; otherwise
          // log what VBM_FISHER_ERROR_MODE did with the failed epochs.
          if(has_vbm_event_error(Event))
            {
              if(Paramfile.exit_on_vbm_error)
                return fatal_vbm_event_error(idx, Event);
              log_fisher_vbm_errors(idx, Event, Paramfile.vbm_fisher_error_mode);
            }

          clock_gettime(CLOCK_REALTIME,&tstart);
        
          //Output the lightcurve if desired
          if(Event.outputthis)
            {
              if(Paramfile.verbosity){printf("outputLightcurve\n"); fflush(stdout);}
              outputLightcurve(&Event,World,&Paramfile,&Sources,&Lenses);
              if(Paramfile.verbosity){printf("lightcurve ouput\n"); fflush(stdout);}

              //Output images if desired
              if(Paramfile.outputImages)
                {
                  if(Paramfile.verbosity){printf("output images\n"); fflush(stdout);}
                  outputImages(&Event, World, &Sources, &Paramfile);
                  if(Paramfile.verbosity){printf("images outputted\n"); fflush(stdout);}
                }
            }
        }
      else if(Paramfile.verbosity)
        {
          printf("lightcurve generation failed (lcerror=%d); skipping photometry, detection, and output steps\n", Event.lcerror);
          fflush(stdout);
        }

      //Write out the events parameters and data to the appropriate file
      if(Event.lcerror || Event.deterror)
	      {
	        if(Event.lcerror)
            sprintf(str,"\nDiscarding event %d (Failed lightcurve generation)", idx);
	        if(Event.deterror)
            sprintf(str,"\nDiscarding event %d (Failed detection criteria)", idx);
	        fmtline(str,WIDTH,"OKAY"); 
		        writeEventParams(&Paramfile, World, &Event, &Sources, &Lenses, &Planets, logfile_ptr);
	      }
      else //otherwise
	      {
	         // Write the .out header from the first event that goes into the
	         // .out. A discarded event never ran detection, so its header would
	         // lack the detection-stage columns (e.g. the Fisher errors) and
	         // every later row would be misaligned.
	         if(!out_header_written)
	           {
	             writeHeader(&Paramfile, &Event, &Sources, &Lenses, &Planets, outfile_ptr);
	             out_header_written = true;
	           }
	         writeEventParams(&Paramfile, World, &Event, &Sources, &Lenses, &Planets, outfile_ptr);
	      }
      clock_gettime(CLOCK_REALTIME,&tend);
      nsec = tend.tv_nsec - tstart.tv_nsec;
      tio += double((tend.tv_sec - tstart.tv_sec) - (nsec<0?1:0))
	+ double(nsec<0?nsec+1000000000:nsec)*1.0e-9; 

    } //end for each event

  // No event reached the .out: still give it a header line, as before.
  if(!out_header_written && !Planets.data.empty())
    writeHeader(&Paramfile, &Event, &Sources, &Lenses, &Planets, outfile_ptr);

  if (fclose(infile_ptr) == -1)
    {
      sprintf(str,"\nClosing files");
      fmtline(str,WIDTH,"FAILED");
      exit(1);
    }
  else 
    {
      sprintf(str,"\nClosing files");
      fmtline(str,WIDTH,"DONE");
    }

  delete[] World;
  delete starfield;
  delete starfieldData;

  clock_gettime(CLOCK_REALTIME,&allend);
  nsec = allend.tv_nsec - allstart.tv_nsec;
  Paramfile.alltime = double((allend.tv_sec - allstart.tv_sec) - (nsec<0?1:0))
    + double(nsec<0?nsec+1000000000:nsec)*1.0e-9;

  cout << "Program timings:\n";
  cout << "Total:          " << Paramfile.alltime << " sec\n";
  cout << "LightcurveGen:  " << tgeneration << " sec\n";
  cout << "Photometry:     " << phottime << " sec\n";
  cout << "Build event:    " << tbuildevent << " sec\n";
  cout << "Time sequencer: " << ttimesequencer << " sec\n";
  cout << "Detection cuts: " << tdetcuts << " sec\n";
  cout << "File io:        " << tio << " sec\n";

  st = time(0);
  printf("Execution ends: %s",ctime(&st));
  clock2str(st,st1);
  
  return(0);
  } catch (const VBMTimeoutError& err) {
    const int exit_code = timeout_exit_code(err.category());
    cerr << "FATAL: Unhandled VBM timeout: " << err.what() << endl;
    cerr << "Timeout category: " << VBMTimeoutError::CategoryName(err.category()) << endl;
    if(!err.where().empty())
      {
        cerr << "Timeout source: " << err.where() << endl;
      }
    if (logfile_ptr.is_open()) {
      logfile_ptr << "FATAL: Unhandled VBM timeout: " << err.what() << endl;
      logfile_ptr << "Timeout category: " << VBMTimeoutError::CategoryName(err.category()) << endl;
      if(!err.where().empty())
        {
          logfile_ptr << "Timeout source: " << err.where() << endl;
        }
      logfile_ptr.flush();
    }
    return exit_code;
  } catch (const std::exception& err) {
    cerr << "FATAL: Unhandled exception: " << err.what() << endl;
    if (logfile_ptr.is_open()) {
      logfile_ptr << "FATAL: Unhandled exception: " << err.what() << endl;
      logfile_ptr.flush();
    }
    return 1;
  }
  
}
