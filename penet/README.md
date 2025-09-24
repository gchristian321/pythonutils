penet -- Package to calculate penetrabilities (coulomb + L)

Provides two utilities:
   1) Original fortran program (penet.exe), which allows penetrabilities
   to be calculated from the command line.
   2) Python utility to do penetrability calculations within python.

Dependencies:
   1) Compatible fortran compiler (gfortran is known to work)
   2) f2py utility
   3) Compatible version of python; python3 is known to work,
   python 2.7 likely will as well.
   4) ame16 package (https://github.tamu.edu/gchristian/ame16.git)

Building:
To compile, run "make" from within this directory.
You may also wish to add this directory to your PYTHONPATH, if you
want to use the python utilities from elsewhere within your system.
To do so add this line to your ~/.bashrc file
   export PYTHONPATH=$PYTHONPATH:/path/to/penet

Running:
To run the fortran program, run ./penet.exe from the command line and
answer the prompts. It will calculate penetrabilities for L=0,1,2,3,4.
**IMPORTANT** - The incident nuclei and resonance energy are *hard coded*.
You will need to modify the nuclear parameters on line 14-19 and the
resonance energy on line 27 and then re-compile in order to run for your
chosen system.

To use the python utilities, type 'from penet import *' from within a
a python session. You can then use the python 'help()' utilities to see
the available functions.