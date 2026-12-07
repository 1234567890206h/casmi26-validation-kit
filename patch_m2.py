import os, glob
_p = sorted(glob.glob('/kaggle/input/**/patch_common.py', recursive=True))[0]
exec(open(_p).read())
install(2)
