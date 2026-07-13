#!/usr/bin/env python -W warning
# plot_par.py
# library for graphical represantation of results obteined with signal_analysis.py

# Copyright (C) 2010-2022 Maria LANCIERI

# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.

# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.

# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.





from __future__ import division
from math import *
import numpy as np
import sys
import matplotlib.pyplot as plt
import matplotlib as mpl
import matplotlib.transforms as transforms
import matplotlib.ticker as mtick
from matplotlib import rc
from matplotlib.colors import LogNorm



def int_surf(ax,lmin,lmax,per,rsp):
    #ppr.int_surf(ax7, 0.1, 2.5, 1.0 / freq_mtc[::-1], psa_mtc[::-1])

    per_shdw = per[(per>=lmin) * (per<=lmax)]
    rsp_shdw = rsp[(per>=lmin) * (per<=lmax)]
    # Sort per_shdw in increasing order and reorder rsp_shdw accordingly
    idx = np.argsort(per_shdw)
    per_shdw = per_shdw[idx]
    rsp_shdw = rsp_shdw[idx]
    per_shdw = np.concatenate(([lmin], per_shdw, [lmax]))
    rsp_shdw = np.concatenate(([0], rsp_shdw, [0]))
    ax.fill(per_shdw, rsp_shdw, facecolor='blue', alpha=0.5)
    

    
def plot_wave (ax,xvar,yvar, **kwargs):
    col = 'k'
    yscl = 'lin'
    for key in kwargs:
        if key == "color":  col = kwargs[key]
        if key == "yscale":  yscl = kwargs[key] 
    ax.plot(xvar,yvar,color = col, lw = 1)
    # Ensure x-limits are scalars even if xvar contains arrays
    xarr = np.asarray(xvar)
    left = float(np.nanmin(xarr))
    right = float(np.nanmax(xarr))
    ax.set_xlim(left, right)
    ax.tick_params(axis='both',  labelsize=18)

    if yscl == 'lin':
        ax.yaxis.set_major_formatter(mtick.FormatStrFormatter('%1.2f'))
    
        if max(abs(yvar)) <= 0.02 and max(abs(yvar)) != 0 :
            ax.yaxis.set_major_formatter(mtick.FormatStrFormatter('%1.1e'))
    
    return ax


def add_im (ax, imlabel, imvalue, imunit, xtesto,ytesto):
    if imvalue == 0:
        txtim  = " %s  0 $%5s$"  % (imlabel,imunit)
    else:
        txtim  = " %s  %3.2e $%5s$"  % (imlabel,imvalue,imunit)
    trans = transforms.blended_transform_factory(ax.transAxes, ax.transAxes)
    txt = ax.text(xtesto,ytesto,txtim,transform=trans)
    txt.set_bbox(dict(boxstyle="round,pad=0.5",edgecolor='k',fill=False,alpha=1))
    txt.set_fontsize(15)
    return ax

def ccmap (colori): 
    cmap = colori
    cmaplist = [cmap(i) for i in range(cmap.N)] #Get all the colors of "hot" colorbar
    cmaplist[0] = (1,1,1,1.0)   #Fix the first level to white
    cmap = mpl.colors.LinearSegmentedColormap.from_list('Custom', cmaplist, 131)   #Customize our cmap

    return (cmap)


            
