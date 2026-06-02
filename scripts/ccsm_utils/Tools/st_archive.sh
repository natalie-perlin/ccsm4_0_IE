#!/bin/sh

#short-term archive script - move model output out of run directory
#to free disc space for next invocation of model run
#must be executed from run directory

#function dispose:
#moves output files to specified area of st archive and will
#process interim files along the way: 
#arg1 => interim files flag
#arg2 => destination
#remaining args => actual files to be processed 
dispose() {
    if [ "$1" == "ifiles_y" ] && [ "$DOUT_S_SAVE_INT_REST_FILES" != "TRUE" ]; then
	shift
	shift
	rm $*       2> /dev/null
    else
	shift
	dest=$1
	mkdir -p $dest
	shift
	mv $* $dest 2> /dev/null
    fi
}

echo ""
echo "st_archive.sh: start of short-term archiving"

#validate required env var settings
if [ -z "$DOUT_S_ROOT" ]; then
    echo "st_archive.sh: error, environment variable DOUT_S_ROOT is required "
    echo "               for root location of short-term archive"
    echo "st_archive.sh: exiting"
    exit 1
fi

sta="${DOUT_S_ROOT}"
mkdir -p ${sta} 2> /dev/null
if [ $? -ne 0 ]; then
    echo "st_archive.sh: error, unable to create short-term archive directory"
    echo "st_archive.sh: exiting"
    exit 1
fi

if [ -z "$DOUT_S_SAVE_INT_REST_FILES" ]; then
    echo "st_archive.sh: warning, environment variable DOUT_S_SAVE_INT_REST_FILES is not "
    echo "               set - using "FALSE" as default for saving interim restart files"
    export DOUT_S_SAVE_INT_REST_FILES=FALSE
fi

if [ "$DOUT_S_SAVE_INT_REST_FILES" == "FALSE" ]; then
    echo "st_archive.sh: restart files from end of run will be saved, "
    echo "               interim restart files will be deleted"
fi

## Check component instance counts

if [ -z "$NINST_ATM" ]; then
    echo "st_archive.sh: warning, NINST_ATM not set -- using 1 instance"
    export NINST_ATM=1
fi

if [ -z "$NINST_LND" ]; then
    echo "st_archive.sh: warning, NINST_LND not set -- using 1 instance"
    export NINST_LND=1
fi

if [ -z "$NINST_ICE" ]; then
    echo "st_archive.sh: warning, NINST_ICE not set -- using 1 instance"
    export NINST_ICE=1
fi

if [ -z "$NINST_OCN" ]; then
    echo "st_archive.sh: warning, NINST_OCN not set -- using 1 instance"
    export NINST_OCN=1
fi

#create directory for restart files with temporary name
if [ -d ${sta}/rest/tempdir ]; then
    rm -rf ${sta}/rest/tempdir
fi
mkdir -p ${sta}/rest/tempdir 2> /dev/null
if [ $? -ne 0 ]; then
    echo "st_archive.sh: error, unable to create rest directory"
    echo "st_archive.sh: exiting"
    exit 1
fi

#populate temp directory with pointer files
set rpointer.*
if [ $# -le 0 ]; then
    echo "st_archive.sh: error, script should be invoked from run directory..."
    echo "               expecting restart pointer files of the form 'rpointer.<component>'"
    echo "               but did not find any: $*"
    echo "st_archive.sh: exiting"
    exit 1
fi
mv $* ${sta}/rest/tempdir

set atm.log.*;               latest=`ls -rt $* 2> /dev/null | tail -1`;                                                      dispose ifiles_n ${sta}/atm/logs $*
set lnd.log.*;               latest=`ls -rt $* 2> /dev/null | tail -1`;                                                      dispose ifiles_n ${sta}/lnd/logs $*
set ice.log.*;               latest=`ls -rt $* 2> /dev/null | tail -1`;                                                      dispose ifiles_n ${sta}/ice/logs $*
set ocn.log.*;               latest=`ls -rt $* 2> /dev/null | tail -1`;                                                      dispose ifiles_n ${sta}/ocn/logs $*
set glc.log.*;               latest=`ls -rt $* 2> /dev/null | tail -1`;                                                      dispose ifiles_n ${sta}/glc/logs $*
set cpl.log.*;               latest=`ls -rt $* 2> /dev/null | tail -1`;                                                      dispose ifiles_n ${sta}/cpl/logs $*
set ccsm*.log.*;             latest=`ls -rt $* 2> /dev/null | tail -1`;                                                      dispose ifiles_n ${sta}/cpl/logs $*

## Archive ATM files
##
## NOTE: Naming style depends if more than one instance is used

if [ $NINST_ATM -eq 1 ]; then

    set atm.log.*;               latest=`ls -rt $* 2> /dev/null | tail -1`;                                                      dispose ifiles_n ${sta}/atm/logs $*

    set ${CASE}.cam?.r.*;        latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
    set ${CASE}.cam?.rs.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
    set ${CASE}.cam?.ra.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
    set ${CASE}.cam?.rh0.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
    set ${CASE}.cam?.rh1.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
    set ${CASE}.cam?.rh2.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
    set ${CASE}.cam?.rh3.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
    set ${CASE}.cam?.rh4.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
    set ${CASE}.cam?.rh5.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
    set ${CASE}.cam?.h0.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/atm/hist $*
    set ${CASE}.cam?.h1.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/atm/hist $*
    set ${CASE}.cam?.h2.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/atm/hist $*
    set ${CASE}.cam?.h3.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/atm/hist $*
    set ${CASE}.cam?.h4.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/atm/hist $*
    set ${CASE}.cam?.h5.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/atm/hist $*
    set ${CASE}.cam?.i.*;        latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/atm/init $*

    set ${CASE}.datm?.r.* ;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
    set ${CASE}.datm?.rb.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
    set ${CASE}.datm?.rs.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
    set ${CASE}.datm?.h.* ;      latest=`ls -rt $* 2> /dev/null | tail -1`;                                              dispose ifiles_n ${sta}/atm/hist $*

else

    ATM_IDX=1

    while [ $ATM_IDX -le $NINST_ATM ]
    do

      set atm.${ATM_IDX}.log.*; latest=`ls -rt $* 2> /dev/null | tail -1`; \
	  dispose ifiles_n ${sta}/atm/logs $*

      set ${CASE}.cam?.${ATM_IDX}.r.*;        latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
      set ${CASE}.cam?.${ATM_IDX}.rs.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
      set ${CASE}.cam?.${ATM_IDX}.ra.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
      set ${CASE}.cam?.${ATM_IDX}.rh0.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
      set ${CASE}.cam?.${ATM_IDX}.rh1.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
      set ${CASE}.cam?.${ATM_IDX}.rh2.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
      set ${CASE}.cam?.${ATM_IDX}.rh3.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
      set ${CASE}.cam?.${ATM_IDX}.rh4.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
      set ${CASE}.cam?.${ATM_IDX}.rh5.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
      set ${CASE}.cam?.${ATM_IDX}.h0.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/atm/hist $*
      set ${CASE}.cam?.${ATM_IDX}.h1.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/atm/hist $*
      set ${CASE}.cam?.${ATM_IDX}.h2.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/atm/hist $*
      set ${CASE}.cam?.${ATM_IDX}.h3.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/atm/hist $*
      set ${CASE}.cam?.${ATM_IDX}.h4.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/atm/hist $*
      set ${CASE}.cam?.${ATM_IDX}.h5.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/atm/hist $*
      set ${CASE}.cam?.${ATM_IDX}.i.*;        latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/atm/init $*

      set ${CASE}.datm?.${ATM_IDX}.r.* ;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
      set ${CASE}.datm?.${ATM_IDX}.rb.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
      set ${CASE}.datm?.${ATM_IDX}.rs.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/atm/rest $*
      set ${CASE}.datm?.${ATM_IDX}.h.* ;      latest=`ls -rt $* 2> /dev/null | tail -1`;                                              dispose ifiles_n ${sta}/atm/hist $*

      ATM_IDX=`expr $ATM_IDX + 1`

    done

    ## Save the random instance PRNG state file

    set atm.random.*; latest=`ls -rt $* 2> /dev/null | tail -1`; \
	mv $latest ${sta}/rest/tempdir 2> /dev/null; \
	dispose ifiles_n ${sta}/atm/rest $*
fi

## Archive ICE files
##
## NOTE: Naming style depends if more than one instance is used

if [ $NINST_ICE -eq 1 ]; then

    set ice.log.*;               latest=`ls -rt $* 2> /dev/null | tail -1`;                                                      dispose ifiles_n ${sta}/ice/logs $*

    set ${CASE}.cice.r.[0-9]*;   latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ice/rest $*
    set ${CASE}.cice.r.volpn*;   latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ice/rest $*
    set ${CASE}.cice.r.dEdd*;    latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ice/rest $*
    set ${CASE}.cice.r.age*;     latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ice/rest $*
    set ${CASE}.cice.h.*;        latest=`ls -rt $* 2> /dev/null | tail -1`;                                                      dispose ifiles_n ${sta}/ice/hist $*
    set ${CASE}.cice.h?.*;       latest=`ls -rt $* 2> /dev/null | tail -1`;                                                      dispose ifiles_n ${sta}/ice/hist $*
    set ${CASE}.cice.i.*;        latest=`ls -rt $* 2> /dev/null | tail -1`;                                                      dispose ifiles_n ${sta}/ice/init $*

    set ${CASE}.camice.r.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ice/rest $*

    set ${CASE}.dice?.r.* ;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ice/rest $*
    set ${CASE}.dice?.rb.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ice/rest $*
    set ${CASE}.dice?.rs.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ice/rest $*
    set ${CASE}.dice?.h.* ;      latest=`ls -rt $* 2> /dev/null | tail -1`;                                                      dispose ifiles_n ${sta}/ice/hist $*

else

    #### NCH TODO: Double-check multi-instance ice naming convention

    ICE_IDX=1

    while [ $ICE_IDX -le $NINST_ICE ]
    do

      set ice.${ICE_IDX}.log.*; latest=`ls -rt $* 2> /dev/null | tail -1`; \
	  dispose ifiles_n ${sta}/ice/logs $*

      set ${CASE}.cice.${ICE_IDX}.r.[0-9]*;   latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ice/rest $*
      set ${CASE}.cice.${ICE_IDX}.r.volpn*;   latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ice/rest $*
      set ${CASE}.cice.${ICE_IDX}.r.dEdd*;    latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ice/rest $*
      set ${CASE}.cice.${ICE_IDX}.r.age*;     latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ice/rest $*
      set ${CASE}.cice.${ICE_IDX}.h.*;        latest=`ls -rt $* 2> /dev/null | tail -1`;                                              dispose ifiles_n ${sta}/ice/hist $*
      set ${CASE}.cice.${ICE_IDX}.h?.*;       latest=`ls -rt $* 2> /dev/null | tail -1`;                                              dispose ifiles_n ${sta}/ice/hist $*
      set ${CASE}.cice.${ICE_IDX}.i.*;        latest=`ls -rt $* 2> /dev/null | tail -1`;                                              dispose ifiles_n ${sta}/ice/init $*

      set ${CASE}.camice.${ICE_IDX}.r.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ice/rest $*

      set ${CASE}.dice?.${ICE_IDX}.r.* ;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ice/rest $*
      set ${CASE}.dice?.${ICE_IDX}.rb.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ice/rest $*
      set ${CASE}.dice?.${ICE_IDX}.rs.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ice/rest $*
      set ${CASE}.dice?.${ICE_IDX}.h.* ;      latest=`ls -rt $* 2> /dev/null | tail -1`;                                              dispose ifiles_n ${sta}/ice/hist $*

      ICE_IDX=`expr $ICE_IDX + 1`

    done

    ## Save the random instance PRNG state file

    set ice.random.*; latest=`ls -rt $* 2> /dev/null | tail -1`; \
	mv $latest ${sta}/rest/tempdir 2> /dev/null; \
	dispose ifiles_n ${sta}/ice/rest $*
fi


## Archive remaining files

set ocn.log.*;               latest=`ls -rt $* 2> /dev/null | tail -1`;                                              dispose ifiles_n ${sta}/ocn/logs $*
set cpl.log.*;               latest=`ls -rt $* 2> /dev/null | tail -1`;                                              dispose ifiles_n ${sta}/cpl/logs $*
set ccsm*.log.*;             latest=`ls -rt $* 2> /dev/null | tail -1`;                                              dispose ifiles_n ${sta}/cpl/logs $*

## Archive LND files
##
## NOTE: Naming style depends if more than one instance is used

if [ $NINST_LND -eq 1 ]; then

set lnd.log.*;               latest=`ls -rt $* 2> /dev/null | tail -1`;                                              dispose ifiles_n ${sta}/lnd/logs $*

set ${CASE}.clm?.r.*;        latest=`ls -rt $* 2> /dev/null | tail -2`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/lnd/rest $*
set ${CASE}.clm?.h0.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/lnd/hist $*
set ${CASE}.clm?.h1.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/lnd/hist $*
set ${CASE}.clm?.h2.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/lnd/hist $*
set ${CASE}.clm?.h3.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/lnd/hist $*
set ${CASE}.clm?.h4.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/lnd/hist $*
set ${CASE}.clm?.h5.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/lnd/hist $*
set ${CASE}.clm?.hv.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/lnd/hist $*
set ${CASE}.clm?.i.*;                                                                                                dispose ifiles_n ${sta}/lnd/init $*

set ${CASE}.dlnd?.r.* ;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/lnd/rest $*
set ${CASE}.dlnd?.rb.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/lnd/rest $*
set ${CASE}.dlnd?.rs.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/lnd/rest $*
set ${CASE}.dlnd?.h.* ;      latest=`ls -rt $* 2> /dev/null | tail -1`;                                              dispose ifiles_n ${sta}/lnd/hist $*

else

    #### NCH TODO: Double-check multi-instance lnd naming convention

    LND_IDX=1

    while [ $LND_IDX -le $NINST_LND ]
    do

      set lnd.${LND_IDX}.log.*; latest=`ls -rt $* 2> /dev/null | tail -1`;  dispose ifiles_n ${sta}/lnd/logs $*

      set ${CASE}.clm?.${LND_IDX}.r.*;        latest=`ls -rt $* 2> /dev/null | tail -2`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/lnd/rest $*
      set ${CASE}.clm?.${LND_IDX}.h0.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/lnd/hist $*
      set ${CASE}.clm?.${LND_IDX}.h1.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/lnd/hist $*
      set ${CASE}.clm?.${LND_IDX}.h2.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/lnd/hist $*
      set ${CASE}.clm?.${LND_IDX}.h3.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/lnd/hist $*
      set ${CASE}.clm?.${LND_IDX}.h4.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/lnd/hist $*
      set ${CASE}.clm?.${LND_IDX}.h5.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/lnd/hist $*
      set ${CASE}.clm?.${LND_IDX}.hv.*;       latest=`ls -rt $* 2> /dev/null | tail -1`; cp $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_n ${sta}/lnd/hist $*
      set ${CASE}.clm?.${LND_IDX}.i.*;                                                                                                dispose ifiles_n ${sta}/lnd/init $*

      set ${CASE}.dlnd?.${LND_IDX}.r.* ;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/lnd/rest $*
      set ${CASE}.dlnd?.${LND_IDX}.rb.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/lnd/rest $*
      set ${CASE}.dlnd?.${LND_IDX}.rs.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/lnd/rest $*
      set ${CASE}.dlnd?.${LND_IDX}.h.* ;      latest=`ls -rt $* 2> /dev/null | tail -1`;                                              dispose ifiles_n ${sta}/lnd/hist $*

      LND_IDX=`expr $LND_IDX + 1`

    done

    ## Save the random instance PRNG state file

    set lnd.random.*; latest=`ls -rt $* 2> /dev/null | tail -1`; \
	mv $latest ${sta}/rest/tempdir 2> /dev/null; \
	dispose ifiles_n ${sta}/lnd/rest $*
fi

set ${CASE}.pop.r.*.hdr;     latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ocn/rest $*
set ${CASE}.pop.r.*0000;     latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ocn/rest $*
set ${CASE}.pop.r.*0000.nc;  latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ocn/rest $*
set ${CASE}.pop.rh.*.hdr;    latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ocn/rest $*
set ${CASE}.pop.rh.*0000;    latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ocn/rest $*
set ${CASE}.pop.rh.*0000.nc; latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ocn/rest $*
set ${CASE}.pop.ro.*;        latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ocn/rest $*
set ${CASE}.pop.d?*;         latest=`ls -rt $* 2> /dev/null | tail -1`;                                              dispose ifiles_n ${sta}/ocn/hist $*
set ${CASE}.pop.h?*;         latest=`ls -rt $* 2> /dev/null | tail -1`;                                              dispose ifiles_n ${sta}/ocn/hist $*

set ${CASE}.camdom.r.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ocn/rest $*
set ${CASE}.camsom.r.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ocn/rest $*
set ${CASE}.docn?.r.* ;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ocn/rest $*
set ${CASE}.docn?.rb.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ocn/rest $*
set ${CASE}.docn?.rs.*;      latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/ocn/rest $*
set ${CASE}.docn?.h.* ;      latest=`ls -rt $* 2> /dev/null | tail -1`;                                              dispose ifiles_n ${sta}/ocn/hist $*

set ${CASE}.cpl.r.*;         latest=`ls -rt $* 2> /dev/null | tail -1`; mv $latest ${sta}/rest/tempdir 2> /dev/null; dispose ifiles_y ${sta}/cpl/rest $*; cplfile=$latest
set ${CASE}.cpl.h* ;         latest=`ls -rt $* 2> /dev/null | tail -1`;                                              dispose ifiles_n ${sta}/cpl/hist $*

#copy back the required files for next restart
dirname=`echo $cplfile | sed "s/\.nc//; s/^.*\.r\.//;"`
if [ -d ${sta}/rest/${dirname} ]; then
    rm -rf ${sta}/rest/${dirname}
fi
mv ${sta}/rest/tempdir ${sta}/rest/${dirname}
cp ${sta}/rest/${dirname}/* .

echo "st_archive.sh: short-term archiving completed successfully"

exit 0
