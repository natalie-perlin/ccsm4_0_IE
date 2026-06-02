./create_newcase -case $WORK/CCSM4_EXP/Ocn1Atm1 -compset JLR -res 0.9x1.25_gx1v5 -verbose -mach cheyenne -pes_file cheyenne_792p.xml -skip_rundb -v
cp -pv ./newcase.csh $WORK/CCSM4_EXP/Ocn1Atm1/README.case
