/*
** This file causes the entry points of my .C routines to be preloaded
** Added at the request of R-core.
** It adds one more layer of protection by declaring the number of arguments,
**  and perhaps a tiny bit of speed
*/
#include "survS.h"
#include "R_ext/Rdynload.h"
#include "Rversion.h"
#include "survproto.h"

#ifdef __clang__
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wcast-function-type-mismatch"
#else
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wcast-function-type"
#endif

#define C_DEF(name, n) {"C" #name, (DL_FUNC) &name, n, NULL}

static const R_CMethodDef Centries[] = {
    C_DEF(agfit5a,  21),
    C_DEF(agfit5b,  19),
    C_DEF(agfit5c,   1),
    C_DEF(agsurv4,    6),
    C_DEF(agsurv5,   10),
    C_DEF(agexact,   21),
    C_DEF(agmart,     9),
    C_DEF(coxdetail, 15),
    C_DEF(coxfit5a, 21),
    C_DEF(coxfit5b, 19),
    C_DEF(coxfit5c,  5),
    C_DEF(coxmart,    8),
    C_DEF(coxmart2,   7),
    C_DEF(coxph_wtest,6),
    C_DEF(coxscho,    8),
    C_DEF(pyears1,   22),
    C_DEF(pyears2,   14),
    C_DEF(survdiff2, 13),
    C_DEF(survfit4,   4),
    {NULL, NULL, 0, NULL}
};

#define CALLDEF(name, n)  {"C" #name, (DL_FUNC) &name, n}

static const R_CallMethodDef Callentries[] = {
    CALLDEF(agfit4,      14),
    CALLDEF(agmart3,      8),
    CALLDEF(agscore2,     6),
    CALLDEF(agscore3,     7),
    CALLDEF(cdecomp,      2),
    CALLDEF(collapse,     6),
    CALLDEF(concordance1, 4), 
    CALLDEF(concordance2, 6), 
    CALLDEF(concordance3, 6),
    CALLDEF(concordance4, 7),
    CALLDEF(concordance5, 5),
    CALLDEF(concordance6, 6),
    CALLDEF(coxcount1,    2),
    CALLDEF(coxcount2,    4),
    CALLDEF(coxexact,     8),
    CALLDEF(coxfit6,      12),
    CALLDEF(coxscore2,    6),
    CALLDEF(coxsurv1,     7),
    CALLDEF(coxsurv2,     9),
    CALLDEF(coxsurv3,     7),
    CALLDEF(coxsurv4,     8),
    CALLDEF(fastkm1,      3),
    CALLDEF(fastkm2,      4),
    CALLDEF(finegray,     6),
    CALLDEF(gchol,        2),
    CALLDEF(gchol_solve,  3),
    CALLDEF(gchol_inv,    2),
    CALLDEF(multicheck,   6),
    CALLDEF(pyears3b,     10),
    CALLDEF(residcsum,    2),
    CALLDEF(survfitaj,    16),
    CALLDEF(survfitkm,   12),
    CALLDEF(survfitresid,10),
    CALLDEF(survreg6,    15),
    CALLDEF(survreg7,    21),
    CALLDEF(survsplit,    3),
    CALLDEF(tmerge,       7),
    CALLDEF(tmerge2,      4),
    CALLDEF(tmerge3,      2),
    CALLDEF(twoclust,     3),
    CALLDEF(zph1,         8),
    CALLDEF(zph2,         9),
    {NULL, NULL, 0}
};

void R_init_survival(DllInfo *dll){
    R_registerRoutines(dll, Centries, Callentries, NULL, NULL);

    /* The following line makes only those routines defined above
       available to outside packages, i.e., internal things like
       dmatrix() are now invisible.
    */
    R_useDynamicSymbols(dll, FALSE); 
    /*
    ** This line makes them only be available via the symbols above
    **  i.e., .Call("tmerge", ) won't work but .Call(Ctmerge, ) will.
    ** This feature was added in version 2.16
    */
#if defined(R_VERSION) && R_VERSION >= R_Version(2, 16, 0)
    R_forceSymbols(dll, TRUE);
#endif
}
    
