AME16
Packages to access nuclear masses from within python. Allows identification
of nuclei by symbols (e.g. "16O", or p,d,t,a for light nuclei), or A,Z values.

Dependencies: pandas, numpy, scipy

To "install", add the current directory to your PYTHONPATH:
   export PYTHONPATH=$PYTHONPATH:/path/to/ame16

Then do this from your python session:
   from ame16 import AME16

All of the relevant calculations are done using an instance of
the AME16 class, which has a empty initializer:
    ame = AME16()

Information on various routines is available using the python
help() utilities.