#! /bin/csh -fv

echo "-------------------------------------------------------------------------"
echo " CCSM PRESTAGE SCRIPT STARTING"

# -------------------------------------------------------------------------
# Determining DIN_LOC_ROOT
# -------------------------------------------------------------------------

echo " - Case input data directory, DIN_LOC_ROOT, is $DIN_LOC_ROOT"
echo " - Checking the existence of input datasets in DIN_LOC_ROOT"

if (`./check_input_data -inputdata $DIN_LOC_ROOT_CSMDATA -check | grep "missing" | wc -l` > 0) then
   echo "The following files were not found in DIN_LOC_ROOT_CSMDATA, $DIN_LOC_ROOT_CSMDATA"
   ./check_input_data -inputdata $DIN_LOC_ROOT_CSMDATA -check
   echo "Invoke the following command to obtain them"
   echo "   ./check_input_data -inputdata $DIN_LOC_ROOT_CSMDATA -export"
   exit -1
else 
   if (($PRESTAGE_DATA == TRUE) && ($DIN_LOC_ROOT != $DIN_LOC_ROOT_CSMDATA)) then
      ./check_input_data -inputdata $DIN_LOC_ROOT_CSMDATA -prestage $DIN_LOC_ROOT
      if ($status != 0) then
          echo  "ERROR ccsm_prestage.csh: prestaging failed"; exit -2
      endif
   endif
endif   

echo " CCSM PRESTAGE SCRIPT HAS FINISHED SUCCESSFULLY"



