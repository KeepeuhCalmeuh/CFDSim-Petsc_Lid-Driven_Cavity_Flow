include ${PETSC_DIR}/lib/petsc/conf/variables
include ${PETSC_DIR}/lib/petsc/conf/rules

main : main.o
	-${CLINKER} -o cavity main.o ${PETSC_LIB}