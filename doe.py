#!/usr/bin/python3
#
# Detection Of Extrema (doe)
# 
# Code designed to detect the position of one or multiple blended peaks in the input data
# either in emission i.e. cross-correlation function mode (-t max, default)
# either in absorption i.e. normalized spectrum mode (-t min)
#
# The standard output lies on one line with:
# - name of the input file
# - number of peaks detected
# - the positions of the peaks and the associated errors (in the same unit as the input data)
#
# Input:   *.dat     (ASCII file with 2 columns [abscissa ordinates] or FITS file (with CRVAL1 and CDELT1 keywords))
# Outputs: *_sd.dat  (selected successives derivatives [abscissa ordinates 1st 2nd 3rd])
#          *_xp.dat  (peaks properties [x x_err f width xwmin xwmax sigma it]
#                     if in addition, a fit of the components is performed, then:
#                        with -G option: [x x_err f width xwmin xwmax sigma it, Gaussian fit (mu, mu_err, sigma, n) + offset] 
#                        with -L option: [x x_err f width xwmin xwmax sigma it, Lorentzian fit (mu, mu_err, gamma, n) + offset]
#                        with -V option: [x x_err f width xwmin xwmax sigma it, Voigtian fit (mu, mu_err, alpha, gamma, n) + offset]
#                        with -R option: [x x_err f width xwmin xwmax sigma it, rotational fit (mu, mu_err, epsilon, vsini, n) + offset]
#          *.png     (if -p or -pp is given, plot of the CCF and its successive derivatives)
#
# History:
# 20260221: Massive code refactoring (split large run_doe into multiple sub-functions) and syntax warning fixes
# 20240126: Add the '-np' option for fitting only NP points around each peak detected
# 20231117: Set the arguments of run_doe as one positional and all the other optional+ outuput dictionary
# 20231106: Set the main part of the code in a function run_doe to be used in import
# 20221106: Add the values of velocities, errors and widths on the plot
#         : Add the '-m' option to force the number of components to fit
#         : Add the internal LEASTSQ parameter to compare Gaussian fitting procedure of scipy.optimize
#         : Refine the plot
#         : in gaussian_filter1d was change from mode='reflect' to mode='nearest' => better behaviour for large sigma values  
#         : break back compatibility for fitting parmaeters: -g => -G, -l => -L, -vf => -V, -r => -R, --VELTOL => COMPTOL 
# 20200609: Missing 0.5 in the exponential of the Gaussian mixture model fit function gmm() (Thanks Kate!)
# 20200713: Add the bounds for the fit and the --velrange input parameter
# 20170608: original version

import sys
import numpy as np
import argparse as ap
import os.path as op
from scipy import ndimage  # for calculating the derivatives
from scipy import special  # for fitting a Voigt profile
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from scipy.optimize import curve_fit, leastsq

#Default parameters
VERSION = 2.7 # DOE version
TYP = 'max'        # Kind of detection (min for absorption spectrum/inverted CCF, max for cross-correlation function)
XAXIS = 'velocity' # Abscissa type ('velocity' in km/s or 'wavelength' in Å)
THRES0 = 0.3  # Default threshold on the CCF (in % of the full amplitude)
THRES2 = 0.1  # Default threshold on the 2nd derivative (in % of the full amplitude)
PLT = False
MODEL_FIT = None # Name of the mixture model function use to fit the peaks
NP_MAX = 5 # Maximum number of peak positions written on the plot
# 
DSIGMA = 2    # [km/s or Å] Step on the SIGMA parameter use for iteration  (when ONE_PASS = False)
N_OFFSET = 10 # Number of points selected on the left and right of the selected CCF and derivatives in addition to imin and imax
#POPT_ERR = [0.0000, -0.0000, -0.0000,  0.0000] # Internal + CCF sampling error estimation using script_fit_bias_precision.py 
LEASTSQ = False #Internal option to compare with a Gaussian fit from the scipy.optimize.leastsq


def find_widths(x, xp, ggf):
   ''' Find width for a given peak using the second derivative
   '''
   z_sign = np.sign(ggf).astype(int)
   idx = np.where(np.diff(z_sign))[0]
   
   xw0 = x[idx]

   xwi = np.zeros(len(xw0))

   #Interpolation of the abscissae
   for ind, i in enumerate(idx):
      # interp need increasing abscissae
      if np.all(np.diff((ggf[i], ggf[i+1])) > 0):
         xwi[ind] = np.interp(0.0, (ggf[i], ggf[i+1]), (x[i], x[i+1]))
      else:
         xwi[ind] = np.interp(0.0, (ggf[i+1], ggf[i]), (x[i+1], x[i]))

   xw = []

   #Select only xwi around selected peaks
   for j in range(len(xp)):
      #for i in range(0, len(xw0)-1,2):
      for i in range(0, len(xw0)-1):
         if xp[j] > xwi[i] and xp[j] < xwi[i+1]:
            xw.append(xwi[i])
            xw.append(xwi[i+1])

   #xw = np.array(sorted(set(xw)))
   xw = np.array(xw)
   #print('xw=', xw)

   #Compute the width for each peak
   wp = np.zeros(len(xp))
   wp = xw[1::2] - xw[0::2]
   #print('wp=', wp)

   #print(len(xw0), len(xw), xw)

   #for ind, i in enumerate(xp):
   #   #dw = np.array(sorted(i-xw))
   #   dw = i - xw
   #   dw_plus = dw[ dw > 0. ]
   #   dw_minus = dw[ dw < 0. ]
   #   print(ind, dw_plus, dw_minus)
   #   if xw.size:
   #      wp[ind] = min(dw_plus) - max(dw_minus)

   return xw, wp

def find_peaks(x, f, ggf, gggf):
   ''' Detect positive sign change on the third derivative z.
       Return positions of the sign change on x, f and ggf 
   '''
   z_sign = np.sign(gggf).astype(int)

   # Example:
   #   -1 -1 -1 +1 +1 +1 -1 -1  np.roll(z_sign, 1)
   # -(-1 -1 +1 +1 +1 -1 -1 -1) z_sign
   #    0  0 -2  0  0 +2  0  0
   # -2 detects the positive sign change while 
   # +2 detects the negative sign change

   zeros = ((np.roll(z_sign, 1) - z_sign) == -2)

   zeros[0] = 0
   msk = zeros == 1
   xp = x[msk]
   fp = f[msk]
   ggfp = ggf[msk]

   idx = np.where(msk)[0]

   # Interpolation of the values 
   xpi = np.zeros(len(idx))
   fpi = np.zeros(len(idx))
   ggfpi = np.zeros(len(idx))

   for ind, i in enumerate(idx):
      xpi[ind] = np.interp(0., (gggf[i-1], gggf[i]), (x[i-1], x[i]))
      fpi[ind] = np.interp(xpi[ind], (x[i-1], x[i]), (f[i-1], f[i]))
      ggfpi[ind] = np.interp(xpi[ind], (x[i-1], x[i]), (ggf[i-1], ggf[i]))

   if False:
      print("fp =", fp)
      print("fpi =", fpi)
      print("ggfp =", ggfp)
      print("ggfpi =", ggfpi)
      print("xp = ", xp)
      print("xpi = ", xpi)

   return xpi, fpi, ggfpi 

def gmm(x, *params):
    '''Gaussian mixture model 
       First element of params is the offset
       Block of three elements gives mu (mean), sig (sigma), n (normalisation factor)
    '''
    y = np.zeros_like(x)
    for i in range(1, len(params), 3):
        mu = params[i]
        sig = params[i+1]
        n = params[i+2]
        y += n * np.exp( -0.5*((x - mu)/sig)**2)
    y += params[0]
    return y

def lmm(x, *params):
    '''Lorentzian mixture model 
       First element of params is the offset
       Block of three elements gives mu (mean), gam (gamma), n (normalisation factor)
    '''
    y = np.zeros_like(x)
    for i in range(1, len(params), 3):
        mu = params[i]
        gam = params[i+1]
        n = params[i+2]
        y += n * gam / np.pi / ((x - mu)**2 + gam**2)
    y += params[0]
    return y

def vmm(x, *params):
    '''Voigtian mixture model
       First element of params is the offset
       Block of four elements gives mu (mean), alp (alpha), gam (gamma), n (normalisation factor)
    '''    
    y = np.zeros_like(x)
    for i in range(1, len(params), 4):
        mu = params[i]
        alp = params[i+1]
        gam = params[i+2]
        n = params[i+3]
        sig = alp / np.sqrt(2 * np.log(2))
        y += n * np.real(special.wofz(((x - mu) + 1j * gam) / sig / np.sqrt(2)))
    y += params[0]
    return y

def rmm(x, *params):
    ''' Rotational mixture model
        First element of params is the offset (currently not used in the fitting process)
        Block of four elements gives mu (mean), eps (epsilon), vr (rotational velocity), n (normalisation factor)
    '''
    y = np.zeros_like(x)
    for i in range(1, len(params), 4):
        mu = params[i]
        eps = params[i+1]
        vr = params[i+2]
        n = params[i+3]
        xx = ((x-mu)/vr)**2
        #xx = xx.compress(xx < 1.)
        r0 = (2+(np.pi/2-2)*eps) / (np.pi*vr*(1-eps/3))
        xx[abs(xx)>1] = 1
        y += n/r0 * (2*(1-eps)*(1-xx)**0.5 + 0.5*np.pi*eps*(1-xx)) / (np.pi*vr*(1-eps/3.))
    y += params[0]
    return y

def load_fits(finp, extn, verb):
    ''' Load and extract data from a FITS file
        finp: input filename
        extn: extension number
        verb: verbosity
    '''
    from astropy.io import fits

    try:
        hdulist = fits.open(finp)
    except:
        print("Input filename does not exist or is not in FITS format.")
        quit(1)

    head = hdulist[extn].header
    y = np.array(hdulist[extn].data).flatten()
    hdulist.close()

    try: 
        crpix = head["CRPIX1"]
    except KeyError: 
        crpix = 1.
    
    try: 
        crval = head["CRVAL1"]
    except KeyError: 
        print("Error: CRVAL1 is undefined in "+finp)
        quit(1)
   
    try: 
        cdelt = head["CDELT1"]
    except KeyError: 
        if verb:
            print("Warning: CDELT1 is undefined in "+finp)
        try: 
            cdelt = head["CD1_1"] # ESO keyword used if CDELT1 is undefined
        except KeyError:
            print("Error: CDELT1 or CD1_1 is undefined in "+finp)
            quit(1)

    try: 
        naxis = head["NAXIS1"]
    except KeyError: 
        naxis = numpy.size(y)

    x_start = crval - (crpix - 1)*cdelt
    x_final = x_start + (naxis-1)*cdelt
    x = np.linspace(x_start, x_final, naxis)
    x_delta = x[1]-x[0]
    if abs(x_delta - cdelt) > 1e-8:
        print("Error: interval problem.")
        quit(1)

    try:
        if head['CTYPE1']=='log(wavelength)':
            x = np.exp(x)
    except KeyError:
        pass

    if verb:
        print("Number of points = ", naxis)
        print("Initial x        = ", x[0])
        print("Final x          = ", x[naxis-1])
        print("Step             = ", cdelt, x_delta)

    return x, y

def load_data(ifn, typ, ext_number, verb, xaxis=XAXIS):
    """
    Load data from FITS, NPY, or TXT file and perform initial preprocessing based on TYP and XAXIS.
    """
    if ifn.endswith('.fits') or ifn.endswith('.fit'):
        x_inp, f_inp = load_fits(ifn, ext_number, verb)
    elif ifn.endswith('.npy'):
        idata = np.load(ifn)
        x_inp, f_inp = idata[0], idata[1]
    else:
        x_inp, f_inp = np.loadtxt(ifn, unpack=True, usecols=(0, 1))

    # Reverse the input data to detect only maxima
    if typ == 'min':
        f_inp = 1 - f_inp

    unit = 'Å' if xaxis == 'wavelength' else 'km/s'

    # Remove absolute very high value probably coming from badly formatted input data
    idx, = np.where(abs(f_inp) < 1.e30)
    if list(idx) != []:
        x0 = x_inp[idx]
        f0 = f_inp[idx]
    else:
        x0 = x_inp
        f0 = f_inp

    return x0, f0, unit


def select_data_range(x0, f0, thres0_rel, n_offset):
    """
    Select data range based on the intensity threshold.
    """
    thres0 = thres0_rel * np.ptp(f0) + min(f0)
    nr = len(x0)
    idx_f0, = np.where(f0[:] > thres0)

    if not len(idx_f0):
        return x0, f0, thres0

    i_plus = 1 if min(idx_f0) > 0 else 0
    imin = min(idx_f0) - i_plus

    i_plus = 2 if max(idx_f0) < nr - 1 else 0
    imax = max(idx_f0) + i_plus

    idx_start = max(0, imin - n_offset)
    idx_end = min(nr, imax + n_offset)

    return x0[idx_start:idx_end], f0[idx_start:idx_end], thres0


def preprocess_data(x, f, n_interp=None):
    """
    Interpolate and normalize the selected data range.
    """
    if n_interp:
        if n_interp < f.size:
            print(f'The number of interpolated points {n_interp} should be larger than the selection {x.size} (change -n option).')
            sys.exit(1)
        xi = np.linspace(min(x), max(x), int(n_interp / x.size) * len(x))
        fi = np.interp(xi, x, f)
        x, f = xi, fi

    dx = x[1] - x[0]
    if dx < 0.:
        x = x[::-1]
        f = f[::-1]
        dx = x[1] - x[0]

    return x, f, dx


def compute_smoothed_derivatives(f, sigma, dx):
    """
    Compute 1st, 2nd, and 3rd derivatives convolved with a Gaussian kernel.
    """
    dxdx = dx**2
    dxdxdx = dx**3

    gf = ndimage.gaussian_filter1d(f, sigma=sigma, order=1, mode='nearest') / dx
    ggf = ndimage.gaussian_filter1d(f, sigma=sigma, order=2, mode='nearest') / dxdx
    gggf = ndimage.gaussian_filter1d(f, sigma=sigma, order=3, mode='nearest') / dxdxdx
    
    return gf, ggf, gggf


def compute_pure_derivatives(x0, f0):
    """
    Compute pure finite-difference derivatives.
    """
    f0d = np.diff(f0, 1)
    f0dd = np.diff(f0d, 1)
    f0ddd = np.diff(f0dd, 1)
    x0d = x0[:-1]
    x0dd = x0d[:-1]
    x0ddd = x0dd[:-1]
    return x0d, f0d, x0dd, f0dd, x0ddd, f0ddd

#def method_err(SIGMA, dx, popt):
#  return abs(popt[0] + popt[1]*SIGMA + popt[2]*dx + popt[3]*SIGMA*dx)

def fit_components(x, f, x0, f0, xp_sel, fp_sel, wp, model_fit, nc, comptol, np_points, leastsq_flag, ncal):
    """
    Fit the selected peaks using a specified mixture model.
    """
    if nc == 0:
        if model_fit in ["Gaussian", "Lorentzian"]:
            npar = 3
            guess = zip(xp_sel, wp/2, fp_sel)
            lbounds = zip(xp_sel - comptol, 0 * wp, -np.inf * fp_sel)
            ubounds = zip(xp_sel + comptol, +np.inf * wp, +np.inf * fp_sel)
        elif model_fit == "Voigtian":
            npar = 4
            guess = zip(xp_sel, wp, wp, fp_sel)
            lbounds = zip(xp_sel - comptol, 1e-6 * np.ones(wp.size), 0 * wp, -np.inf * fp_sel)
            ubounds = zip(xp_sel + comptol, +np.inf * wp, +np.inf * wp, +np.inf * fp_sel)
        elif model_fit == "rotational":
            npar = 4
            guess = zip(xp_sel, 0.6 * np.ones(wp.size), wp, fp_sel)
            lbounds = zip(xp_sel - comptol, 0 * np.ones(wp.size), 1e-6 * np.ones(wp.size), -np.inf * fp_sel)
            ubounds = zip(xp_sel + comptol, 1.0 * np.ones(wp.size), +np.inf * wp, +np.inf * fp_sel)

    elif nc > 0:
        vguess = [x[np.argmax(f)] + i * 15 for i in range(nc)]
        fguess = [max(f) / (i + 1) for i in range(nc)]
        if model_fit in ["Gaussian", "Lorentzian"]:
            npar = 3
            guess = zip(vguess, nc * [5.], fguess)
            lbounds = zip(vguess - comptol * np.ones(nc), 0 * np.ones(nc), 0 * np.ones(nc))
            ubounds = zip(vguess + comptol * np.ones(nc), +np.inf * np.ones(nc), +np.inf * np.ones(nc))
        elif model_fit == "Voigtian":
            npar = 4
            vguess = [x[np.argmax(f)] + i * 3 for i in range(nc)]
            guess = zip(vguess, nc * [5.], nc * [5.], fguess)
            lbounds = zip(vguess - comptol * np.ones(nc), 1e-6 * np.ones(nc), 0 * np.ones(nc), -np.inf * np.ones(nc))
            ubounds = zip(vguess + comptol * np.ones(nc), +np.inf * np.ones(nc), +np.inf * np.ones(nc), +np.inf * np.ones(nc))
        elif model_fit == "rotational":
            npar = 4
            vguess = [x[np.argmax(f)] + i * 3 for i in range(nc)]
            guess = zip(vguess, nc * [0.6], nc * [5.], fguess)
            lbounds = zip(vguess - comptol * np.ones(nc), 0 * np.ones(nc), 1e-6 * np.ones(nc), -np.inf * np.ones(nc))
            ubounds = zip(vguess + comptol * np.ones(nc), 1.0 * np.ones(nc), +np.inf * np.ones(nc), +np.inf * np.ones(nc))
    else:
        return None

    guess = [min(f0)] + [i for sublist in guess for i in sublist]
    lbounds = [min(f0) - 0.1 * np.ptp(f0)] + [i for sublist in lbounds for i in sublist]
    ubounds = [min(f0) + 0.3 * np.ptp(f0)] + [i for sublist in ubounds for i in sublist]

    if model_fit == "Gaussian":
        mmf = gmm
    elif model_fit == "Lorentzian":
        mmf = lmm
    elif model_fit == "Voigtian":
        mmf = vmm
    elif model_fit == "rotational":
        mmf = rmm

    if np_points:
        m = np.zeros(len(x), dtype=bool)
        for xp, exp in zip(xp_sel, fp_sel): # We don't use exp (xp_sel_err) here technically in original code
            i = np.argmin(abs(x - xp))
            m[max(0, i - np_points) : min(len(x), i + np_points + 1)] = True
        xfit = x[m]
        ffit = f[m]
    else:
        xfit = x.copy()
        ffit = f.copy()

    try:
        popt, pcov = curve_fit(mmf, xfit, ffit, p0=guess, bounds=(lbounds, ubounds))
        perr = np.sqrt(np.diag(pcov))
    except Exception as e:
        print("MODEL_FIT FAILED:", e)
        return None

    # Another way to fit data
    popt2, perr2 = None, None
    if leastsq_flag:
        errfunc = lambda guess, x, f: gmm(x, *guess) - f
        try:
            popt2, pcov2, infodict, mesg, success = leastsq(errfunc, guess.copy(), args=(x, f), full_output=1, ftol=1.e-3, xtol=1.e-3)
            perr2 = np.sqrt(np.diag(pcov2))
        except Exception:
            popt2 = np.nan * np.array(guess)
            perr2 = np.nan * np.array(guess)

    # Process results into dictionary
    c_mmf = popt[0]
    mu_mmf = popt[1::npar]
    mu_mmf_err = perr[1::npar]
    n_mmf = popt[npar::npar]
    
    idx = mu_mmf.argsort()
    mu_mmf = mu_mmf[idx]
    mu_mmf_err = mu_mmf_err[idx]
    n_mmf = n_mmf[idx]

    result = {
        'model_name': model_fit,
        'mmf': mmf,
        'popt': popt,
        'perr': perr,
        'c_mmf': c_mmf,
        'mu_mmf': mu_mmf,
        'mu_mmf_err': mu_mmf_err,
        'n_mmf': n_mmf,
        'xfit': xfit,
        'ffit': ffit,
        'popt2': popt2,
        'perr2': perr2
    }

    if model_fit in ["Gaussian", "Lorentzian"]:
        sig_mmf = popt[2::npar]
        result['sig_mmf'] = sig_mmf[idx]
    elif model_fit == "Voigtian":
        alp_mmf = popt[2::4]
        gam_mmf = popt[3::4]
        result['alp_mmf'] = alp_mmf[idx]
        result['gam_mmf'] = gam_mmf[idx]
    elif model_fit == 'rotational':
        eps_mmf = popt[2::4]
        vr_mmf = popt[3::4]
        result['eps_mmf'] = eps_mmf[idx]
        result['vr_mmf'] = vr_mmf[idx]

    return result

def save_outputs(ofn1, ofn2, xp_sel, xp_sel_err, fp_sel, wp, xwmin, xwmax, sigma, count, fit_res, no_outputs, no_output2, typ, x, f, gf, ggf, gggf, nc):
    """
    Format and save the peak properties and successive derivatives.
    """
    # Only if 2/3 peaks has a common width
    if len(xwmin) > 0 and len(xp_sel) > 0:
        if len(xwmin) != len(xp_sel): # Use len(xw)//2 logically, but arrays passed in directly
            wp = np.array(len(xp_sel) * list(wp))
            xwmin = np.array(len(xp_sel) * list(xwmin))
            xwmax = np.array(len(xp_sel) * list(xwmax))

    # Case where we force the number of components
    if (xp_sel.size == 1) & (nc > 1):
        xp_sel = np.array(nc * list(xp_sel))
        xp_sel_err = np.array(nc * list(xp_sel_err))
        fp_sel = np.array(nc * list(fp_sel))
        wp = np.array(nc * list(wp))
        xwmin = np.array(nc * list(xwmin))
        xwmax = np.array(nc * list(xwmax))
    elif (xp_sel.size > 1) & (nc > xp_sel.size > 1):
        print('Warning: output files will not reflect the number of components requested for the fit.')

    if typ == 'min':
        fp_sel = 1 - fp_sel

    if not no_outputs:
        if fit_res:
            model_fit = fit_res['model_name']
            c_mmf = fit_res['c_mmf']
            mu_mmf = fit_res['mu_mmf']
            mu_mmf_err = fit_res['mu_mmf_err']
            n_mmf = fit_res['n_mmf']
            
            common_data = list(zip(xp_sel, xp_sel_err, fp_sel, wp, xwmin, xwmax, sigma * np.ones(wp.size), count * np.ones(wp.size), mu_mmf, mu_mmf_err))

            if model_fit == "Gaussian":
                data = [(*row, s, n, c) for row, s, n, c in zip(common_data, fit_res['sig_mmf'], n_mmf, c_mmf * np.ones(wp.size))]
                np.savetxt(ofn1, data, fmt='%8.3f %8.3f %10.5f %7.3f %8.3f %8.3f %8.3f %3.0f %8.3f %5.3f %7.3f %6.3f %6.4f', header='x x_err f width xwmin xwmax sigma it, Gaussian fit (mu, mu_err, sigma, n) + offset')
            elif model_fit == "Lorentzian":
                data = [(*row, s, n, c) for row, s, n, c in zip(common_data, fit_res['sig_mmf'], n_mmf, c_mmf * np.ones(wp.size))]
                np.savetxt(ofn1, data, fmt='%8.3f %8.3f %10.5f %7.3f %8.3f %8.3f %8.3f %3.0f %8.3f %5.3f %7.3f %6.3f %6.4f', header='x x_err f width xwmin xwmax sigma it, Lorentzian fit (mu, mu_err, gamma, n) + offset')
            elif model_fit == "Voigtian":
                data = [(*row, a, g, n, c) for row, a, g, n, c in zip(common_data, fit_res['alp_mmf'], fit_res['gam_mmf'], n_mmf, c_mmf * np.ones(wp.size))]
                np.savetxt(ofn1, data, fmt='%8.3f %10.5f %7.3f %7.3f %8.3f %8.3f %8.3f %3.0f %8.3f %5.3f %7.3f %7.3f %6.3f %6.4f', header='x x_err f width xwmin xwmax sigma it, Voigtian fit (mu, mu_err, alpha, gamma, n) + offset')
            elif model_fit == 'rotational':
                data = [(*row, e, v, n, c) for row, e, v, n, c in zip(common_data, fit_res['eps_mmf'], fit_res['vr_mmf'], n_mmf, c_mmf * np.ones(wp.size))]
                np.savetxt(ofn1, data, fmt='%8.3f %8.3f %10.5f %7.3f %8.3f %8.3f %8.3f %3.0f %8.3f %5.3f %7.3f %7.3f %6.3f %6.4f', header='x x_err f width xwmin xwmax sigma it, rotational fit (mu, mu_err, epsilon, vsini, n) + offset')
        else:
            np.savetxt(ofn1, list(zip(xp_sel, xp_sel_err, fp_sel, wp, xwmin, xwmax, sigma * np.ones(wp.size), count * np.ones(wp.size))), fmt='%8.3f %8.3f %9.3f %7.3f %8.3f %8.3f %8.3f %3.0f', header='x x_err f width xwmin xwmax sigma it')

    if not no_output2:
        np.savetxt(ofn2, list(zip(x, f, gf, ggf, gggf)), fmt='%10.3f %10.3e %10.3e %10.3e %10.3e', header='x f gf ggf gggf')

def plot_control_panel(ifn, thres0, thres2, sigma, unit, x_inp, x, f, x0, f0, gf, ggf, gggf, n_interp, one_pass, count, nc, typ, xaxis, xp_tot, xp_sel, xp_sel_err, wp, xw, fit_res, leastsq_flag, n_points, lab, np_max, xmin, xmax, ymin, ymax, pure_der_flag, ofn3, plt_mode):
    """
    Generate and save (or display) the diagnostic control plot.
    """
    title = op.basename(ifn) + ' (' + str(len(x_inp)) + ') \n'
    title += f'[THRES0 = {int(thres0*100)}%, THRES2 = {int(thres2*100)}%, SIGMA = {sigma:.1f} {unit}'
    if n_interp: title += f', N = {n_interp}'
    if not one_pass: title += f', IT = {count}'
    if nc: title += f', NC = {nc}'
    title += ']'

    plt.figure(figsize=(8, 7), dpi=100, facecolor='w', edgecolor='k')
    plt.subplots_adjust(hspace=0.05)
    plt.rc('font', size=13)

    plt1 = plt.subplot(411)
    plt2 = plt.subplot(412, sharex=plt1)
    plt3 = plt.subplot(413, sharex=plt1)
    plt4 = plt.subplot(414, sharex=plt1)

    for i in (plt1, plt2, plt3, plt4):
        for j in xp_tot:
            i.axvline(x=j, ls='solid', color='0.95', lw=0.2)

    to_plot = (lambda y: 1 - y) if typ == 'min' else (lambda y: y)

    plt1.plot(x0, to_plot(f0), '-', lw=1, color='0.50', label='original')
    plt1.plot(x, to_plot(f), 'ko', ms=1.5, label='selection')

    if fit_res:
        mmf = fit_res['mmf']
        popt = fit_res['popt']
        model_fit = fit_res['model_name']

        plt1.plot(x0, to_plot(mmf(x0, *popt)), 'b-', label=model_fit + ' fit')

        npeaks = nc if nc else xp_sel.size
        if npeaks > 1:
            mu_mmf = fit_res['mu_mmf']
            n_mmf = fit_res['n_mmf']
            c_mmf = fit_res['c_mmf']

            if model_fit == 'Gaussian':
                for mu, sig, n in zip(mu_mmf, fit_res['sig_mmf'], n_mmf):
                    ytemp = n * np.exp(-0.5 * ((x0 - mu) / sig)**2) + c_mmf
                    plt1.plot(x0, to_plot(ytemp), '-b', lw=1, alpha=0.3)
            elif model_fit == 'Lorentzian':
                for mu, gam, n in zip(mu_mmf, fit_res['sig_mmf'], n_mmf):
                    ytemp = n * gam / np.pi / ((x0 - mu)**2 + gam**2) + c_mmf
                    plt1.plot(x0, to_plot(ytemp), '-b', lw=1, alpha=0.3)
            elif model_fit == 'Voigtian':
                for mu, alp, gam, n in zip(mu_mmf, fit_res['alp_mmf'], fit_res['gam_mmf'], n_mmf):
                    sig = alp / np.sqrt(2 * np.log(2))
                    ytemp = n * np.real(special.wofz(((x0 - mu) + 1j * gam) / sig / np.sqrt(2))) + c_mmf
                    plt1.plot(x0, to_plot(ytemp), '-b', lw=1, alpha=0.3)
            elif model_fit == 'rotational':
                for mu, eps, vr, n in zip(mu_mmf, fit_res['eps_mmf'], fit_res['vr_mmf'], n_mmf):
                    xx = ((x0 - mu) / vr)**2
                    r0 = (2 + (np.pi / 2 - 2) * eps) / (np.pi * vr * (1 - eps / 3))
                    xx[abs(xx) > 1] = 1
                    ytemp = n / r0 * (2 * (1 - eps) * (1 - xx)**0.5 + 0.5 * np.pi * eps * (1 - xx)) / (np.pi * vr * (1 - eps / 3.)) + c_mmf
                    plt1.plot(x0, to_plot(ytemp), '-b', lw=1, alpha=0.3)

        if leastsq_flag and fit_res.get('popt2') is not None:
            popt2 = fit_res['popt2']
            if not np.any(np.isnan(popt2)):
                fit2 = gmm(x, *popt2)
                plt1.plot(x, to_plot(fit2), 'g-', label='Gaussian fit (leastsq)')
        if n_points:
            plt1.plot(fit_res['xfit'], to_plot(fit_res['ffit']), '.r', label='Used in the fit')

    if typ == 'min':
        plt1.axhline(y=1, ls='dotted', color='0.00', alpha=0.4, lw=0.5)
    plt1.axhline(y=to_plot(thres0 * np.ptp(f0) + min(f0)), ls='solid', color='r', lw=0.5)

    if lab:
        plt1.set_title(lab, fontsize=15)
    elif title:
        plt1.set_title(title, fontsize=8)

    plt2.plot(x, gf, 'k-o', ms=1.5, label='1st smoothed')
    plt3.plot(x, ggf, 'k-o', ms=1.5, label='2nd smoothed')
    plt3.axhline(y=-thres2*(max(ggf)-min(ggf)), ls='solid', color='r', lw=0.5)
    
    for i in range(0, len(xw) - 1, 2):
        plt3.plot(xw[i:i+2], np.array([0, 0]), 'k-', lw=2)

    plt4.plot(x, gggf, 'k-o', ms=1.5, label='3rd smoothed')

    if xaxis == 'velocity':
        plt4.set_xlabel('$v$ [km/s]', size=15)
    elif xaxis == 'wavelength':
        plt4.set_xlabel('$\\lambda$ [Å]', size=15)

    if pure_der_flag:
        x0d, f0d, x0dd, f0dd, x0ddd, f0ddd = compute_pure_derivatives(x0, f0)
        plt2.plot(x0d, f0d, '-', color='0.8', lw=0.5, label='1st derivative', zorder=0)
        plt3.plot(x0dd, f0dd, '-', color='0.8', lw=0.5, label='2nd derivative', zorder=0)
        plt4.plot(x0ddd, f0ddd, '-', color='0.8', lw=0.5, label='3rd derivative', zorder=0)

    for i in (plt1, plt2, plt3, plt4):
        i.legend(frameon=True, loc=1, fontsize=10)
        i.yaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1, 2, 5, 9, 10], prune='lower'))
        i.ticklabel_format(axis='y', style='plain', scilimits=(-2, 2), useOffset=False)
        i.axvline(x=0, ls='dotted', color='0.00', alpha=0.4, lw=0.5)
        i.axhline(y=0, ls='dotted', color='0.00', alpha=0.4, lw=0.5)

        for j in xp_sel:
            i.axvline(x=j, ls='solid', color='0.00', lw=0.7)

        if fit_res:
            for j in fit_res['mu_mmf']:
                plt1.axvline(x=j, ls='solid', color='b', lw=0.7)
                if leastsq_flag:
                    plt1.axvline(x=j, ls='solid', color='g', lw=0.7)

    for i in (plt1, plt2, plt3):
        i.tick_params(axis='both', which='both', direction='in', top=True, bottom=True, labelbottom=False)
    plt4.tick_params(axis='both', which='both', direction='in', top=True, bottom=True, labelbottom=True)

    Dx = max(x) - min(x)
    
    if xmin and xmax:
        plt1.set_xlim([xmin, xmax])
    elif xmin and not xmax:
        plt1.set_xlim([xmin, -xmin])
    elif xmax and not xmin:
        plt1.set_xlim([-xmax, xmax])
    else:
        if xaxis == 'velocity':
            plt1.set_xlim([min(x) - 1.6 * Dx, max(x) + 1.6 * Dx])
        else:
            plt1.set_xlim([min(x), max(x)])

    y_plot = 1 - f0 if typ == 'min' else f0
    x_lo, x_hi = plt1.get_xlim()
    in_xlim = (x0 >= x_lo) & (x0 <= x_hi)
    y_vis = y_plot[in_xlim] if np.any(in_xlim) else y_plot
    y_span = np.ptp(y_vis)
    y_margin = 0.1 * y_span if y_span > 0 else 0.1
    auto_ymin = np.min(y_vis) - y_margin
    auto_ymax = np.max(y_vis) + y_margin

    y_lo = ymin if ymin is not None else auto_ymin
    y_hi = ymax if ymax is not None else auto_ymax
    plt1.set_ylim([y_lo, y_hi])

    if xp_sel.size > np_max:
        plt4.text(0.05, 0.1, str(xp_sel.size) + ' components', transform=plt1.transAxes)
    else:
        sym = '\\lambda' if xaxis == 'wavelength' else 'v'
        for ind, (itm1, itm2) in enumerate(zip(xp_sel[:np_max], xp_sel_err[:np_max])):
            textv = '${}_{}$ = {:7.3f} \u00B1 {:.3f} {}'.format(sym, ind + 1, itm1, itm2, unit)
            try:
                textw = '$w_{}$ = {:7.3f} {}'.format(ind + 1, wp[ind], unit)
            except IndexError:
                pass
            ycord = 0.8 - ind / 6.
            plt4.text(0.02, ycord, textv, transform=plt4.transAxes, fontsize=9)
            try:
                plt3.text(0.02, ycord, textw, transform=plt3.transAxes, fontsize=9)
            except NameError:
                pass

        for ind in range(max(nc, xp_sel.size)):
            if fit_res:
                model_fit = fit_res['model_name']
                mu_mmf = fit_res['mu_mmf']
                mu_mmf_err = fit_res['mu_mmf_err']
                
                if model_fit in ['Gaussian', 'Lorentzian']:
                    width = 2 * fit_res['sig_mmf'][ind] if ind < len(fit_res['sig_mmf']) else 0
                elif model_fit == 'Voigtian':
                    width = 2 * fit_res['alp_mmf'][ind] / np.sqrt(2 * np.log(2)) if ind < len(fit_res['alp_mmf']) else 0
                elif model_fit == 'rotational':
                    width = fit_res['vr_mmf'][ind] if ind < len(fit_res['vr_mmf']) else 0
                
                try:
                    textv_gf = '${}_{}$={:7.3f}\u00B1{:.3f} ($w_{}$={:.3f}) {}'.format(sym, ind + 1, mu_mmf[ind], mu_mmf_err[ind], ind + 1, width, unit)
                    ycord = 0.8 - ind / 6.
                    plt1.text(0.02, ycord, textv_gf, transform=plt1.transAxes, color='blue', fontsize=9)
                except IndexError:
                    pass

                if leastsq_flag and fit_res.get('popt2') is not None and not np.any(np.isnan(fit_res['popt2'])):
                    try:
                        mu_gmm2 = fit_res['popt2'][1::3]
                        mu_gmm_err2 = fit_res['perr2'][1::3]
                        textv_gf2 = '${}_{}$={:7.3f}\u00B1{:.3f} {}'.format(sym, ind + 1, mu_gmm2[ind], mu_gmm_err2[ind], unit)
                        ycord2 = 0.4 - ind / 6.
                        plt1.text(0.02, ycord2, textv_gf2, transform=plt1.transAxes, color='green', fontsize=9)
                    except IndexError:
                        pass

    if ofn3:
        plt.savefig(ofn3, dpi=150, orientation='landscape', bbox_inches='tight')

    if plt_mode == 2:
        plt.show()
    elif plt_mode == 1:
        plt.draw()

def run_doe(IFN, VERSION=VERSION, BLA=False, TYP='max', XAXIS=XAXIS, PLT=None, EXT_NUMBER=0, NO_OUTPUTS=False, NO_OUTPUT2=False, THRES0=THRES0, THRES2=THRES2, SIGMA0=None, N=None, N_OFFSET=N_OFFSET, ONE_PASS=False, COMPTOL=20, Gaussian_FIT=False, Lorentzian_FIT=False, Voigtian_FIT=False, ROTATIONAL_FIT=False, NC=0, NP=0, XMIN=None, XMAX=None, YMIN=None, YMAX=None, NOT=False, LAB=None, PURE_DER=False):
    
    # 1. Initialization and Fitting Model Selection
    if Gaussian_FIT: MODEL_FIT = "Gaussian"
    elif Lorentzian_FIT: MODEL_FIT = "Lorentzian"
    elif Voigtian_FIT: MODEL_FIT = "Voigtian"
    elif ROTATIONAL_FIT: MODEL_FIT = "rotational"
    else: MODEL_FIT = None
  
    if TYP not in ('min', 'max'):
        print('The type option -t accepts only "min" or "max" values.')
        sys.exit(1)

    if XAXIS not in ('velocity', 'wavelength'):
        print('The x-axis option -x accepts only "velocity" or "wavelength" values.')
        sys.exit(1)
  
    # 2. Data Loading and Initial Processing
    x0, f0, unit = load_data(IFN, TYP, EXT_NUMBER, BLA, XAXIS)
    
    # 3. Data Range Selection based on Threshold
    x_sel, f_sel, thres0_abs = select_data_range(x0, f0, THRES0, N_OFFSET)
    
    # 4. Interpolation and Normalization
    x, f, dx = preprocess_data(x_sel, f_sel, N)

    NR = len(x0)
    Dx = max(x) - min(x) if len(x) > 0 else 0
    
    if not SIGMA0:
        if XAXIS == 'velocity':
            SIGMA0 = 3 * dx 
        elif XAXIS == 'wavelength':
            SIGMA0 = 20 * len(x) / (Dx * 3.e5 / x.mean()) if Dx > 0 else 1.0

    # Output file names
    parstr = f"_doe_{THRES0:3.2f}_{THRES2:3.2f}_{SIGMA0:3.1f}_{N_OFFSET:0>2.0f}"
    OFN1 = op.basename(IFN[:-4]) + parstr + '_xp.dat' 
    OFN2 = op.basename(IFN[:-4]) + parstr + '_sd.dat' 
    OFN3 = op.basename(IFN[:-4]) + parstr + '.png' if PLT else None

    # 5. Iterative Derivative Smoothing and Peak Finding
    count = 0
    SIGMA = SIGMA0
    xp_sel = np.zeros(0)
    fp_sel = np.zeros(0)
    wp = np.zeros(0)
    xw = np.zeros(0)
    xwmin = np.zeros(0)
    xwmax = np.zeros(0)
    
    while True:
        gf, ggf, gggf = compute_smoothed_derivatives(f, SIGMA, dx)
        xp_tot, fp_tot, ggfp_tot = find_peaks(x, f, ggf, gggf)
        
        thres2_abs = THRES2 * (max(ggf) - min(ggf))
  
        if len(xp_tot) < 1:
            warn_text = "No peaks detected"
            xp_sel, xw = np.zeros(0), np.zeros(0)
            NO_OUTPUTS = True
            break
  
        crit = ggfp_tot < -thres2_abs
        idx = np.where(crit)[0]
        
        xp_sel = xp_tot[idx]
        fp_sel = fp_tot[idx]
        ggfp_sel = ggfp_tot[idx]
  
        if len(xp_sel) < 1:
            warn_text = "No peaks selected"
            xw = np.zeros(0)
            NO_OUTPUTS = True      
            break
  
        xw, wp = find_widths(x, xp_sel, ggf)
        xwmin = xw[::2]
        xwmax = xw[1::2]
  
        if xw.size == 0 or wp.size == 0:
            warn_text = "Warning: DOE cannot measure the width of the second derivative! Maybe the SIGMA parameter is too high? Or use '-n' option to interpolate on more absicssa."
            print(warn_text)
            xw = np.nan * np.ones(xp_sel.size)
            wp = np.nan * np.ones(xp_sel.size)
            xwmin = np.nan * np.ones(xp_sel.size)
            xwmax = np.nan * np.ones(xp_sel.size)
        
        if wp.size == 0 or len(set(wp)) == len(xp_sel) or ONE_PASS:
            break
        else:
            count += 1
            SIGMA += DSIGMA

    # 6. Error Estimation
    xp_sel_err = [(x0[1] - x0[0]) / 2 for _ in range(xp_sel.size)] if len(x0) > 1 else [0] * xp_sel.size

    # 7. Console Output (Verbose)
    if BLA:
        print(f"\nDetection Of Extrema - Version {VERSION} - Thibaut Merle - Verbose mode activated \n")
        print(f"Cross-correlation function-like input (TYP = {TYP})" if TYP == 'max' else f"Spectrum-like input (TYP = {TYP})")
        print(f"Number of the abscissa points: NR = {NR}")
        print(f"Step: dx = {dx:6.4f} {unit}")     
        print(f"Relative threshold on the CCF/spectrum:    THRES0   = {THRES0*100}% => Absolute threshold: {thres0_abs:10.3e}")
        # Estimating imin/imax just for print to match old output loosely
        print(f" Total number of abscissa selected for the derivatives:        {len(x):>4d}")
        if N: print(f" Interpolation activated, number of abscissa:              N = {N:>4d}")
        print(f" Interval of abscissa:    [{min(x)}, {max(x)}] {unit}, range of {np.ptp(x):8.3f} {unit}" if len(x)>0 else "No data selected.")
        print(f"Initial derivative smoothing parameter:    SIGMA0   = {SIGMA0:4.1f} {unit}")
        if count:
            print(f"Automatic iteration performed to smooth the derivatives:")
            print(f" Number of iterations:                 IT       = {count}")
            print(f" Step in SIGMA:                        DSIGMA   = {DSIGMA}")
            print(f' Final derivative smoothing parameter: SIGMA    = {SIGMA:5.1f} {unit}')
        print(f"\nNumber of ascending zeros on the third derivative:     {xp_tot.size}")   
        print(f"\nRelative threshold on the 2nd derivative:  THRES2   = {THRES2*100}% => Absolute threshold: {-thres2_abs:10.3e}")
        print(f"\nNumber of RV components kept on the second derivative: {xp_sel.size}")
        print(" ".join(['{:8.3f} \u00B1 {:5.3f}'.format(i, j) for i, j in zip(xp_sel, xp_sel_err)]))
        
        if MODEL_FIT:
            print(f'\nFit the CCF with a {MODEL_FIT} mixture model.')
            if NC: print(rf'/!\ User requires to fit {NC} components.')

    if not MODEL_FIT and NC > 0:
        print(f"'-m' option runs with the fitting options [-G, -L, -V, -R]")
        sys.exit(1)

    # 8. Fitting Components
    fit_res = None
    if MODEL_FIT and (xp_sel.size > 0 or NC > 0):
        fit_res = fit_components(x, f, x0, f0, xp_sel, fp_sel, wp, MODEL_FIT, NC, COMPTOL, NP, LEASTSQ, N)

    # 9. Console Output (Verbose Fit Info)
    if BLA:
        if fit_res:
            print(f'Tolerance for each component:          COMPTOL = {COMPTOL} {unit}')
            if NP: print(f'Number of points selected around each peak: NP = {NP}')
            print(" ".join(['{:8.3f} \u00B1 {:5.3f}'.format(i, j) for i, j in zip(fit_res['mu_mmf'], fit_res['mu_mmf_err'])]))
        
        if NO_OUTPUTS: print('No output required.')
        elif NO_OUTPUT2: 
            print("Outputs:\n Successive derivatives output:", OFN2, "\n Components output:            ", OFN1)
        if PLT: print(' Control plot:                 ', OFN3)

    # 10. Write Output Files
    save_outputs(OFN1, OFN2, xp_sel, xp_sel_err, fp_sel, wp, xwmin, xwmax, SIGMA, count, fit_res, NO_OUTPUTS, NO_OUTPUT2, TYP, x, f, gf, ggf, gggf, NC)

    npeaks = NC if NC else xp_sel.size

    # 11. Standard Standard Output
    if not BLA:
        print(IFN, npeaks, end=' ')
        if xp_sel.size == 0:
            print(warn_text + str(count) + ')')
        
        if not fit_res:
            print(" ".join(['{:8.3f} \u00B1 {:5.3f}'.format(i, j) for i, j in zip(xp_sel, xp_sel_err)]))
        else:
            print(" ".join(['{:8.3f} \u00B1 {:5.3f}'.format(i, j) for i, j in zip(fit_res['mu_mmf'], fit_res['mu_mmf_err'])]))

    # 12. Plotting
    if PLT:
        plot_control_panel(IFN, THRES0, THRES2, SIGMA, unit, x0, x, f, x0, f0, gf, ggf, gggf, N, ONE_PASS, count, NC, TYP, XAXIS, xp_tot, xp_sel, xp_sel_err, wp, xw, fit_res, LEASTSQ, NP, LAB, NP_MAX, XMIN, XMAX, YMIN, YMAX, PURE_DER, OFN3, PLT)

    # 13. Return Data Dictionary
    xp_fit = (np.array([np.nan]), np.array([np.nan]), np.array([np.nan]), np.array([np.nan]), np.array([np.nan]), np.array([np.nan]))
    if fit_res:
        if MODEL_FIT == 'Gaussian':
            xp_fit = (fit_res['mu_mmf'], fit_res['mu_mmf_err'], fit_res['sig_mmf'], fit_res['n_mmf'], fit_res['c_mmf'] * np.ones(fit_res['mu_mmf'].size))
        elif MODEL_FIT in ["Lorentzian", "Voigtian", 'rotational']:
            print(f'{MODEL_FIT} output setup not yet completely implemented for function return.')

    return {'xp_sel': xp_sel, 'xp_sel_err': xp_sel_err, 'xp_fit': xp_fit}



#######################################################################################


if __name__ == '__main__':

  np.set_printoptions(linewidth=sys.maxsize)

  #Command line arguments
  parser = ap.ArgumentParser(description=f'Detection Of Extrema (DOE). Version {VERSION}. Use successive derivatives to find blended components.', epilog='2022-11-06 Thibault Merle')
  #Positional
  parser.add_argument('ifn', help='Input filename [x, f] in unicode format or FITS (with CRVAL1 and CDELT1 defined).')
  #Optional -- general behaviour
  group1 = parser.add_argument_group('General behaviour')
  group1.add_argument('-v', '--verbose', action='store_true', default=False, help='verbosity')
  group1.add_argument('-t', '--type', default=TYP, help='Extrema to find: min for absorption spectrum, max for cross-correlation function (default = '+TYP+').')
  group1.add_argument('-x', '--xaxis', choices=['velocity', 'wavelength'], default=XAXIS, help='Abscissa type: velocity (km/s) or wavelength (Å) (default = '+XAXIS+').')
  group1.add_argument('-p', '--plot', action='count', default=None, help='"-p" write a plot, "-pp" and display it.')
  group1.add_argument('-e', '--extension_number', type=int, default=0, help='Input FITS extension number (default: 0)')
  group1.add_argument('-i', '--ignore_outputs', action='store_true', default=False, help='Do not write the outputs *_xp.dat and *_sd.dat') 
  group1.add_argument('-i2', '--ignore_output2', action='store_true', default=False, help='Do not write the output *_sd.dat') 
  #Optional -- Code parameters
  group2 = parser.add_argument_group('Code parameters')
  group2.add_argument('-c', '--thres0', type=float, default=THRES0, help='threshold on the intensity in percent of the full scale (default = '+str(THRES0)+').')
  group2.add_argument('-d', '--thres2', type=float, default=THRES2, help='threshold on the 2nd derivative of the intensity in percent of the full scale (default = '+str(THRES2)+').')
  group2.add_argument('-s', '--sigma', type=float, default=None, help='Standard deviation for the Gaussian kernel in km/s or Å used to smooth the derivatives.')
  group2.add_argument('-n', type=int, default=None, help='Number of interpolated points required for the input data (should be larger than the number of selected x points.)')
  group2.add_argument('-no', '--n_offset', type=int, default=N_OFFSET, help='Number of points below/above the CCF threshold taken on the left and right of the selected CCF')
  group2.add_argument('-1', '--one_pass', action='store_true', default=False, help='One pass without automatic adjustment of SIGMA (no iteration)')
  #Optional -- Fitting parameters
  group4 = parser.add_argument_group('Fitting parameters')
  group4.add_argument('--comptol', type=float, default=20, help='Fit tolerance on x position for each x component in km/s or Å (default: 20).')
  group4.add_argument('-G', '--Gaussian_fit', action='store_true', default=False, help='Fit the detected peaks with Gaussian function and give the velocities fitted on the line command.')
  group4.add_argument('-L', '--Lorentzian_fit', action='store_true', default=False, help='Fit the detected peaks with Lorentzian function and give the velocities fitted on the line command.')
  group4.add_argument('-V', '--Voigtian_fit', action='store_true', default=False, help='Fit the detected peaks with Voigt function and give the velocities fitted on the line command.')
  group4.add_argument('-R', '--rotational_fit', action='store_true', default=False, help='Fit the detected peaks with rotational function and give the velocities fitted on the line command.')
  group4.add_argument('-m', type=int, default=0, help='Number of components to fit (it forces DOE to fit this number of RV components).')
  group4.add_argument('-np', type=int, default=0, help='Number of x points taken around each peak detected.')
  #Optional -- Graphical parameters
  group3 = parser.add_argument_group('Graphical parameters')
  group3.add_argument('-xmin', '--xmin', type=float, default=None, help='x minimum value for the plot')
  group3.add_argument('-xmax', '--xmax', type=float, default=None, help='x maximum value for the plot')
  group3.add_argument('--ymin', type=float, default=None, help='y minimum value for the CCF/flux of the plot')
  group3.add_argument('--ymax', type=float, default=None, help='y maximum value for the CCF/flux of the plot')
  group3.add_argument('-not', '--no_title', action='store_true', default=False, help='Do not display the title over the plot.')
  group3.add_argument('-lab', '--label', type=str, default=None, help='Display a label in place of title.')
  group3.add_argument('--pure_derivative', action='store_true', default=False, help='Show the pure derivative without smoothing.')
  
  args = parser.parse_args()
  
  res = run_doe(args.ifn, VERSION=VERSION, BLA=args.verbose, TYP=args.type, XAXIS=args.xaxis, PLT=args.plot, EXT_NUMBER=args.extension_number, NO_OUTPUTS=args.ignore_outputs, NO_OUTPUT2=args.ignore_output2,\
                THRES0=args.thres0, THRES2=args.thres2, SIGMA0=args.sigma, N=args.n, N_OFFSET=args.n_offset, ONE_PASS=args.one_pass,\
                COMPTOL=args.comptol, Gaussian_FIT=args.Gaussian_fit, Lorentzian_FIT=args.Lorentzian_fit, Voigtian_FIT=args.Voigtian_fit, ROTATIONAL_FIT=args.rotational_fit, NC=args.m, NP=args.np,\
                XMIN=args.xmin, XMAX=args.xmax, YMIN=args.ymin, YMAX=args.ymax, NOT=args.no_title, LAB=args.label, PURE_DER=args.pure_derivative)
  
  #print(res)



