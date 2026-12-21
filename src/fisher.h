#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include "strfns.h"
#include "structures.h"

#include "info.h"
#include "mathFns.h"
#include "constdefs.h"
void fisherMatrix(struct filekeywords* Paramfile, struct event *Event, struct obsfilekeywords World[], struct slcat *Sources, struct slcat *Lenses);

// gullsFish (fisher.cpp): apply VBM_FISHER_ERROR_MODE after fisherMatrix.
// Returns true when the event has no usable Fisher matrix (a VBM failure in
// mode 0 or 1); in mode 0 the event is also flagged for discard. Sets the
// number of failed and dropped epochs.
bool fisherVbmErrorNoMatrix(struct filekeywords* Paramfile, struct event* Event,
                            int* nfailed, int* ndropped);
