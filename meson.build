# Experimental Meson build of the mocsy Python extension (Python >= 3.12, where numpy.distutils is gone)
# Build:  make -f Makefile.meson            (or: meson setup build && meson compile -C build)
project('mocsy', 'c', 'fortran',
        version : '2.5.0',
        default_options : ['warning_level=1', 'buildtype=release'])

py = import('python').find_installation(pure : false)

# precision: 2 = double (default, kind map kind_map_d), 1 = single (kind_map_s)
precision = get_option('precision')
kind_map = precision == 2 ? 'kind_map_d' : 'kind_map_s'

incdir_numpy = run_command(py, ['-c', 'import numpy; print(numpy.get_include())'],
                           check : true).stdout().strip()
incdir_f2py  = run_command(py, ['-c', 'import numpy.f2py; print(numpy.f2py.get_include())'],
                           check : true).stdout().strip()
inc_np = include_directories(incdir_numpy, incdir_f2py)

add_project_arguments(['-ffree-line-length-none', '-cpp', '-DUSE_PRECISION=' + precision.to_string()],
                      language : 'fortran')

# src/singledouble.f90 is generated from singledouble.m4
m4 = find_program('m4')
singledouble = custom_target('singledouble',
  input   : 'src/singledouble.m4',
  output  : 'singledouble.f90',
  capture : true,
  command : [m4, '-DUSE_PRECISION=' + precision.to_string(), '@INPUT@'])

gsw = [
  'src/GSW/gsw_mod_kinds.f90', 'src/GSW/gsw_mod_teos10_constants.f90', 'src/GSW/gsw_mod_toolbox.f90',
  'src/GSW/gsw_mod_error_functions.f90', 'src/GSW/gsw_mod_baltic_data.f90', 'src/GSW/gsw_mod_saar_data.f90',
  'src/GSW/gsw_mod_specvol_coefficients.f90',
  'src/GSW/gsw_t_from_ct.f90', 'src/GSW/gsw_ct_from_t.f90', 'src/GSW/gsw_ct_from_pt.f90',
  'src/GSW/gsw_pt_from_ct.f90', 'src/GSW/gsw_pt_from_t.f90', 'src/GSW/gsw_pt0_from_t.f90',
  'src/GSW/gsw_gibbs_pt0_pt0.f90', 'src/GSW/gsw_entropy_part.f90', 'src/GSW/gsw_entropy_part_zerop.f90',
  'src/GSW/gsw_gibbs.f90', 'src/GSW/gsw_sp_from_sa.f90', 'src/GSW/gsw_sa_from_sp.f90', 'src/GSW/gsw_saar.f90',
  'src/GSW/gsw_sp_from_sa_baltic.f90', 'src/GSW/gsw_sa_from_sp_baltic.f90',
  'src/GSW/gsw_util_xinterp1.f90', 'src/GSW/gsw_util_indx.f90', 'src/GSW/gsw_add_barrier.f90',
  'src/GSW/gsw_add_mean.f90', 'src/GSW/gsw_rho.f90', 'src/GSW/gsw_specvol.f90']

# same list and order as SOURCES in the Makefile (singledouble first); DNAD.f90 is compiled but not wrapped
mocsy_src = [
  'src/lcase.f90', 'src/eos.f90', 'src/sw_adtg.f90', 'src/sw_ptmp.f90', 'src/sw_temp.f90',
  'src/tpot.f90', 'src/tis.f90', 'src/p80.f90', 'src/phsolvers.f90', 'src/rho.f90',
  'src/rhoinsitu.f90', 'src/depth2press.f90', 'src/constants.f90', 'src/varsolver.f90',
  'src/vars.f90', 'src/derivauto.f90', 'src/derivnum.f90', 'src/errors.f90', 'src/buffesm.f90',
  'src/buffsun.f90', 'src/buffderiv.f90', 'src/buffderiv_an.f90', 'src/isocapnic.f90', 'src/oaeeff.f90', 'src/p2fCO2.f90', 'src/f2pCO2.f90', 'src/gasx.f90']

# f2py wrapper generation: same skip list as the Makefile target mocsy.so
f2py_skip = ['skip:', 'vars_sprac', ':', 'skip:', 'vars_pertK', ':', 'skip:', 'varsolver_dnad', ':',
  'skip:', 'constants_dnad', ':', 'skip:', 'sw_ptmp_dnad', ':', 'skip:', 'sw_temp_dnad', ':',
  'skip:', 'sw_adtg_dnad', ':', 'skip:', 'rho_dnad', ':', 'skip:', 'equation_at_dnad', ':',
  'skip:', 'solve_at_general_dnad', ':', 'skip:', 'tcsv2tis_dnad', ':']

wrap = custom_target('mocsy-f2py',
  input   : [singledouble, mocsy_src],
  output  : ['mocsymodule.c', 'mocsy-f2pywrappers2.f90'],
  command : [py, '-m', 'numpy.f2py', '@INPUT@', '-m', 'mocsy', '--lower',
             '--f2cmap', meson.current_source_dir() / kind_map,
             '--build-dir', '@OUTDIR@'] + f2py_skip)

py.extension_module('mocsy',
  [singledouble, gsw, 'src/DNAD.f90', mocsy_src, wrap,
   incdir_f2py / 'fortranobject.c'],
  include_directories : inc_np,
  dependencies : py.dependency(),
  install : true)
