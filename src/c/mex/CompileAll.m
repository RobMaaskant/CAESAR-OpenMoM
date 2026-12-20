% Compile the seven reactions with the separate-complex MATLAB API.
out     = fileparts(mfilename('fullpath'));
src     = fileparts(out);
options = {'-R2017b', '-outdir', out, ['-I' src], ...
           'CFLAGS=$CFLAGS -std=c11 -O2 -pthread', 'LDFLAGS=$LDFLAGS -pthread'};
if ispc
    % Use a MinGW-w64 compiler with C complex arithmetic and pthreads.
    config  = fullfile(matlabroot, 'bin', 'win64', 'mexopts', 'mingw64.xml');
    options = [{'-f', config}, options];
end

common = fullfile(src, 'common.c');
clear fm_EJ_fn fm_HJ_fn n_fm_HJ_fn n_fm_EJ_fn fm_fn n_fm_fn fm_n_fn;
mex(options{:}, fullfile(src, 'fm_EJ_fn.c'),   common);
mex(options{:}, fullfile(src, 'fm_HJ_fn.c'),   common);

mex(options{:}, fullfile(src, 'n_fm_HJ_fn.c'), common);
mex(options{:}, fullfile(src, 'n_fm_EJ_fn.c'), common);

mex(options{:}, fullfile(src, 'fm_fn.c'),      common);
mex(options{:}, fullfile(src, 'n_fm_fn.c'),    common);
mex(options{:}, fullfile(src, 'fm_n_fn.c'),    common);
addpath(out);
