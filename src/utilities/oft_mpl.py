#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
import sys
import numpy
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

def close_handler(event):
    if event.key == 'q':
        sys.exit(0)
    if event.key == 'w':
        plt.close(event.canvas.figure)

# def pick_handler(event):
#     if isinstance(event.artist, Line2D):
#         thisline = event.artist
#         xdata = thisline.get_xdata()
#         ydata = thisline.get_ydata()
#         minlist = numpy.sqrt((xdata - event.mouseevent.xdata)**2. + (ydata - event.mouseevent.ydata)**2.)
#         mind = numpy.unravel_index(minlist.argmin(), xdata.shape)
#         print('pick: x = {0}, y = {1}'.format(xdata[mind], ydata[mind]))

class plot:
    def __init__(self, figure=1, subplots=None, use_scientific=True):
        if subplots is None:
            self.fig, ax_tmp = plt.subplots(num=figure, tight_layout=True)
            self.ax = [ax_tmp]
        else:
            self.fig, self.ax = plt.subplots(subplots, 1, num=figure, sharex=True, tight_layout=True)
        if use_scientific:
            for ax in self.ax:
                ax.ticklabel_format(style='sci', scilimits=(0, 0))
        self.cid = self.fig.canvas.mpl_connect('key_press_event', close_handler)
        # self.pid = self.fig.canvas.mpl_connect('pick_event', pick_handler)

    def add_plot(self, xdata=None, ydata=None, type='line', xlabel=None, ylabel=None,
                 label=None, subplot=1, grid=True, include_xzero=True, include_yzero=False, ybounds_data=None):
        # Create axes for current plot
        curr_plot = self.ax[subplot-1]
        curr_plot.grid(grid)
        # Plot desired type
        if (xdata is not None) and (ydata is not None):
            if type == 'line':
                line, = curr_plot.plot(xdata, ydata, picker=4, label=label)
            elif type == 'semix':
                line, = curr_plot.semilogx(xdata, ydata, picker=4, label=label)
            elif type == 'semiy':
                line, = curr_plot.semilogy(xdata, ydata, picker=4, label=label)
            else:
                raise ValueError("Invalid plot type: {0}".format(type))
            # Add error bounds if provided
            if ybounds_data is not None:
                curr_plot.fill_between(xdata, ybounds_data[0], ybounds_data[1], color=line.get_color(), alpha=0.25)
        # Force X=0 and Y=0 on plot
        if include_xzero or include_yzero:
            curr_plot.autoscale()
            if include_xzero:
                curr_plot.set_xlim(left=0)
            if include_yzero:
                curr_plot.set_ylim(bottom=0)
        # Add X-Axis label
        if (xlabel is not None) and (len(self.ax) == subplot):
            curr_plot.set_xlabel(xlabel)
        # Add Y-Axis label
        if ylabel is not None:
            curr_plot.set_ylabel(ylabel)

    def show_legend(self, subplot=-1):
        if subplot > 0:
            curr_plot = self.ax[subplot-1]
            curr_plot.legend()
        else:
            for curr_plot in self.ax:
                curr_plot.legend()

    def post_format(self):
        if len(self.ax) > 1:
            self.fig.align_ylabels(self.ax)
