def execfile(fname):
    try:
        f = open(fname)
        fdata = f.read()
        f.close()
    except:
        print('ERROR: File: \'',fname,'\' does not exist!', sep='')
        return
    exec(fdata)
