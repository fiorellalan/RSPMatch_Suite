#!/usr/bin/env python3

#
# RSPMatch Spectral Matching - Ground Motion Selection and Spectral Matching
# Copyright (C) 2010-2022 Maria LANCIERI
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
#

import numpy as np    
import scipy as sp
import matplotlib.pylab as plt
import matplotlib as mpl
import matplotlib.transforms as transforms
from matplotlib.backends.backend_pdf import PdfPages
import sys
import os
from matplotlib import cm 
import signal_analysis

tool = signal_analysis.mytools()

def plot_para(place, par, sigma, par_seed, par_mtc, ax, bb):

    if bb == 0:
        ax.errorbar(place,par,yerr=sigma, fmt='o', color='k')
        ax.plot(place, par_seed, marker='o', color='red')
        ax.plot(place, par_mtc, marker='o', color='blue')
    else:
        ax.errorbar(place, par,yerr=sigma,  fmt = 'o', color='k',    label='RFS V.II prediction')
        ax.scatter    (place, par_seed,      marker = 'o', color='red',  label='seed')
        ax.scatter    (place, par_mtc,      marker = 'o', color='blue', label='matched')
        handles, labels = ax.get_legend_handles_labels()
        lgd = ax.legend(handles, labels, loc='lower left', bbox_to_anchor=(1,-0.0))
    
def read_target (filename):
    freq = []
    amp = []
    with open(filename) as spectra:
        for iii in range(3):
            next(spectra)
        for line in spectra:
            line = line.split()
            freq.append(np.float64(line[0]))
            amp.append(np.float64(line[3]))
    freq = np.array(freq)        
    amp = np.array(amp)
    return freq, amp


def read_rspout (filename,index,tpad):
    freq = []
    target = []
    computed = []
    initial = []
    tpeak = []
    print(filename)
    with open(filename) as spectra:
        for iii,lll in enumerate(spectra):
            if iii == 5:
                ttt = lll.split("in")
                text = "%s in\n%s\n" % (ttt[0], ttt[1])
            if iii == 14:
                ttt = lll.split("=")
                text2 = "%s\n%s\n" % (ttt[0], ttt[1])
            #Frequency range of spectral matching
            try:
                check_freq = lll.split()[0]    
                if check_freq == 'Frequency':
                    freq_min = lll.split()[5]                   
                    freq_max = lll.split()[6]          
            except:
                print('No')       
            if iii > index :
                freq.append(np.float64(lll.split()[0]))       
                target.append(np.float64(lll.split()[2]))
                computed.append(np.float64(lll.split()[3]))
                initial.append(np.float64(lll.split()[4]))
                tpeak.append(np.float64(lll.split()[6]))
                
    freq = np.array(freq)                
    target = np.array(target)
    computed = np.array(computed)
    initial =  np.array(initial)
    tpeak = np.array(tpeak)-tpad
    return freq,target,computed,initial,tpeak,freq_min,freq_max, text, text2    

def read_acc(filename):    
    t0 = 0

    time = []
    amp = []
    with open(filename) as acc:
        for iii, lll in enumerate(acc):
            if iii == 1:
                npts = np.int64(lll.split()[0])
                delta_t = np.float64(lll.split()[1])                
                npad = np.int64(lll.split()[2])
                t0 
                print(delta_t)
            if iii > 1: 
                amp_list = lll.split()
                for pos,el in enumerate(amp_list):
                    t0 = t0 + float(delta_t)
                    amp.append(np.float64(el))
                    time.append(t0-float(delta_t))
                 
    print (filename, "Len acc before padding:",len(amp),len(time),npts,npad)
    time = np.array(time[npad::])-npad*float(delta_t)
    amp = np.array(amp[npad::])    
    npad = int(npad)
    tpad = npad * float(delta_t)
    print("Len acc",len(amp),len(time),"Len match", (npts-npad), time[0])
    return time,amp,tpad                     


try:
    inputfile = sys.argv[1]                   
except:
    print("Usage %s input_file [suffix]" % sys.argv[0])   
    sys.exit()

suffix = sys.argv[2] if len(sys.argv) > 2 else ""

fig_rsp = plt.figure(1,figsize=(8,11.5))
fig_acc = plt.figure(2,figsize=(8,11.5))
fig_stock = plt.figure(3,figsize=(8,11.5))


cmap = plt.cm.plasma
cmaplist = [cmap(i) for i in range(cmap.N)]
cmaplist[0] = (1,1,1,1.0)
cmap = mpl.colors.LinearSegmentedColormap.from_list('Custom', cmaplist, 256)


#read input files
with open(inputfile) as allfile:
    for num, line in enumerate(allfile):
        if num == 0:
            passes = line.split()[0]
            passes = int(passes)
        if num > 0:    
            infile = line.split("\n")[0]
            with open(infile) as run:
                for iii,lll in enumerate(run):
                    if iii == 5:
                        flag = lll.split()[0]
                        if flag == 0:
                            index = 37
                            index_freq = 28
                        else:
                            index = 38    
                            index_freq = 29
                        print(index)        
                    if iii == 16:        
                        filetarget = lll.split("\n")[0]
                    if iii == 17:
                        acc_in = lll.split("\n")[0]
                    if iii == 18:
                        acc_out = lll.split("\n")[0]
                    if iii == 19:
                        spect_out = lll.split("\n")[0]
                    if iii == 20:
                        spect_unm = lll.split("\n")[0]

                print( acc_out, spect_out)

                freq1, amp = read_target(filetarget)
                """
                # Save target spectrum
                outname = sys.argv[1].split('.inp')[0] + f'_target_spectrum_pass{num}.txt'
                np.savetxt(outname, np.column_stack([freq1, amp]),
                           header='Frequency(Hz)  Amplitude', fmt='%12.6e')
                print(f'Target spectrum saved to {outname}')
                """
                time_match, acc_match, tpad_match = read_acc(acc_out)   
                freq,targ,comp,ini,tpeak,freq_min,freq_max,text,text2 = read_rspout(spect_out,index,tpad_match)

                if num == 1:
                    time_or, acc_or, tpad_or= read_acc(acc_in)
                    ax1 = fig_acc.add_subplot(passes+1,1,1)
                    ax1.plot(time_or,acc_or,'k',lw=0.5)
                    Ytpeak = np.ones(len(tpeak)) * (np.max(acc_or))
                    ax1.plot(tpeak,Ytpeak, '.',color = 'red', lw = 0.5)
                    #ax1.set_xlim([time_or[0], time_or[-1]])

                    stock_or,X,Y,extent_or =  tool.stockwell(acc_or,time_or)
                    Stock_min = np.min(np.abs(stock_or).flat)
                    Stock_max = np.max(np.abs(stock_or).flat)
                    
                    bounds = np.linspace(Stock_min,Stock_max,256)
                    norm_or = mpl.colors.BoundaryNorm(bounds, cmap.N)
                    ax2 = fig_stock.add_subplot(passes+1,1,1)
                    ax2.imshow(np.abs(stock_or), interpolation="nearest",extent=extent_or, cmap=cmap, norm=norm_or)
                    ax2.axis('tight')
               
                time_match, acc_match, tpad_match = read_acc(acc_out)    

                stock_match,X,Y,extent_match =  tool.stockwell(acc_match,time_match)

                ax0 = fig_rsp.add_subplot(passes,1,num)

                trans = transforms.blended_transform_factory(ax0.transAxes, ax0.transAxes)
                t = ax0.text(0.0,0.6,text,transform=trans)

                if num == 1:
                    t = ax0.text(0.0,0.1,text2,transform=trans)

                ax0.loglog(freq1,amp,'--',color='k',lw=2, label='Target Spectrum')
                ax0.loglog(freq,comp,'r',lw=1, label='Matched Spectrum')
                ax0.loglog(freq,ini,'gray',lw=1, label='Inital Spectrum')
                print("Matched Frequency Range:", freq_min, freq_max)
                #ax0.axvline(freq_min,lw=2,color='k',label = "Frequency Range" )
                #ax0.axvline(freq_max,lw=2,color='k')
                ax0.set_xlim([0.01,100])
                ax0.tick_params(axis='both', which='major', labelsize=10)
                ax0.tick_params(axis='both', which='minor', labelsize=8)


                plt.legend(loc=2, prop={'size':'12'})
                
                ax1 = fig_acc.add_subplot(passes+1,1,num+1)
                ax1.plot(time_match,acc_match,'k',lw=0.5)

                Ytpeak = np.ones(len(tpeak)) * (np.max(acc_match))
                ax1.plot(tpeak,Ytpeak, '.',color = 'red', lw = 0.5)

                Stock_min = np.min(np.abs(stock_match).flat)
                Stock_max = np.max(np.abs(stock_match).flat)
                bounds = np.linspace(Stock_min,Stock_max,256)
                norm_match = mpl.colors.BoundaryNorm(bounds, cmap.N)
                ax2 = fig_stock.add_subplot(passes+1,1,num+1)
                ax2.imshow(np.abs(stock_match), interpolation="nearest",extent=extent_match, cmap=cmap) #, norm=norm_match)
                ax2.axis('tight')
                ax2.plot(tpeak,freq, '.',markerfacecolor = 'None', markeredgecolor='k')
                
             
                
                if num == passes:
                    fig_diffe = plt.figure(4,figsize=(8,11.5))
                    print("FIG",num)
                    ax3 = fig_diffe.add_subplot(511)
                    ax3.plot(time_or,acc_or,'k',lw=1, label="Original")
                    ax3.plot(time_match,acc_match,'r',lw=0.5,label="Matched")
                    delta = time_or[1]-time_or[0]
                    ax3.plot(tpeak,Ytpeak, '.',markerfacecolor = 'None', markeredgecolor='k')
                    handles, labels = ax3.get_legend_handles_labels()
                    ax3.legend(handles[::-1], labels[::-1])

                    ax3 = fig_diffe.add_subplot(512)
                    ax3.plot(time_match,acc_or-acc_match,'k',label='Original-Matched')
                    handles, labels = ax3.get_legend_handles_labels()
                    ax3.legend(handles[::-1], labels[::-1])
                    
                    ax3 = fig_diffe.add_subplot(513)
                    #
                    Xsize_or, Ysize_or = np.shape(stock_or)
                    Xsize_mt, Ysize_mt = np.shape(stock_match)
                    Xsize_min = np.min([Xsize_or, Xsize_mt])
                    Ysize_min = np.min([Ysize_or, Ysize_mt])
                    print (Xsize_or, Ysize_or)
                    print (Xsize_mt, Ysize_mt) 
                    print (Xsize_min,Ysize_min)
                    print (np.shape(np.abs(stock_or[0:10][0:20])))
                    print (np.shape(np.abs(stock_match[0:10][0:20])))
                    #
                    Stock_min = np.min((np.abs(stock_or[:Xsize_min , :Ysize_min]) - np.abs(stock_match[:Xsize_min , :Ysize_min])).flat)
                    Stock_max = np.max((np.abs(stock_or[:Xsize_min , :Ysize_min]) - np.abs(stock_match[:Xsize_min , :Ysize_min])).flat)
                    BBB = np.max([np.abs(Stock_min),np.abs(Stock_max)])
                    bounds = np.linspace(-1*BBB,BBB,256)
                    norm_diff = mpl.colors.BoundaryNorm(bounds, cmap.N)
                    im = ax3.imshow(np.abs(stock_or[:Xsize_min , :Ysize_min])-np.abs(stock_match[:Xsize_min , :Ysize_min]), interpolation="nearest",extent=extent_match, cmap="PRGn", norm=norm_diff)
                    #
                    trans = transforms.blended_transform_factory(ax3.transAxes, ax3.transAxes)
                    text = "Original - Matched\nGreen Original > Matched\nPurple Original < Matched"
                    t = ax3.text(0.6,0.6,text,transform=trans)
                    #
                    ax3.axis('tight')
                    ax3.plot(tpeak,freq, '.',markerfacecolor = 'None', markeredgecolor='k')
                    #
                    ax3 = fig_diffe.add_subplot(514)
                    Stock_min = np.min(np.abs(stock_match).flat)
                    Stock_max = np.max(np.abs(stock_match).flat)
                    bounds = np.linspace(Stock_min,Stock_max,256)
                    norm_match = mpl.colors.BoundaryNorm(bounds, cmap.N)
                    ax3.imshow(np.abs(stock_match), interpolation="nearest",extent=extent_match, cmap=cmap, norm=norm_match, label="Matched")
                    ax3.axis('tight')
                    ax3.plot(tpeak,freq, '.',markerfacecolor = 'None', markeredgecolor='k')
                    trans = transforms.blended_transform_factory(ax3.transAxes, ax3.transAxes)
                    text = "Original"
                    t = ax3.text(0.85,0.8,text,transform=trans)
                    
                    ax3 = fig_diffe.add_subplot(515)
                    Stock_min = np.min(np.abs(stock_or).flat)
                    Stock_max = np.max(np.abs(stock_or).flat)
                    bounds = np.linspace(Stock_min,Stock_max,256)
                    norm = mpl.colors.BoundaryNorm(bounds, cmap.N)
                    ax3.imshow(np.abs(stock_match), interpolation="nearest",extent=extent_match, cmap=cmap, norm=norm,label='Matched')
                    ax3.axis('tight')
                    ax3.plot(tpeak,freq, '.',markerfacecolor = 'None', markeredgecolor='k',label="Max Oscillators")
                    trans = transforms.blended_transform_factory(ax3.transAxes, ax3.transAxes)
                    text = "Matched"
                    t = ax3.text(0.85,0.8,text,transform=trans)
                    
fig_dir = f"Figures{suffix}"
os.makedirs(fig_dir, exist_ok=True)
pdf_name = os.path.join(fig_dir, sys.argv[1].split('.inp')[0] + suffix + '.pdf')
pp = PdfPages(pdf_name)
print(pdf_name)
fig_rsp.tight_layout()
pp.savefig(fig_rsp)
pp.savefig(fig_acc)
print("Saving")
pp.savefig(fig_stock)
pp.savefig(fig_diffe)
pp.close()
