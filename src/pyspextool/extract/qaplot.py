import numpy as np
import numpy.typing as npt
import matplotlib.pyplot as pl
from matplotlib import rc
from matplotlib.ticker import AutoMinorLocator



from pyspextool.plot.limits import get_spectra_range
from pyspextool.io.check import check_parameter

def plot_1d_residuals(
        plot_info:dict,
        residuals:npt.ArrayLike,
        residual_columns:npt.ArrayLike,
        goodbad:npt.ArrayLike,
        rms:float | int,
        dispersion_degree:int):

    """
    To plot residuals for a 1D fit in a device independent way

    residuals : ndarray
        An (npoints, ) array of residuals

    """

    fig = pl.figure(num=plot_info['plot_number'], 
                    figsize=plot_info['figure_size']*plot_info['scale'])

    axes1 = fig.add_subplot(111)

    # Get the plot range 
            
    yrange = [-10 * rms * 1e4, 10 * rms * 1e4]
            
    # Get the number of good and bad points for the label

    zgood = goodbad == 1
    ntot = np.sum(zgood)
    
    zbad = goodbad == 0
    nbad = np.sum(zbad)

    # residuals as a function of column number 
                
    axes1.axhline(y=0, linestyle='dotted', color='black')

    axes1.scatter(residual_columns[zgood], residuals[zgood],
                  color='red', edgecolors='black',
                  s=8 ** 2, alpha=0.8)
    
    if nbad !=0:
        axes1.plot(residual_columns[zbad], residuals[zbad], 's',
                   markersize=13, markerfacecolor='none', color='black')
                
        axes1.set(xlabel='Column (pixels)', ylabel=r'Residual ($\mathrm{\AA}$)')
                
        axes1.set_ylim(ymin=yrange[0], ymax=yrange[1])

            
    # Label the fit
                
    label = r'$\lambda$ degree=' + str(dispersion_degree) + \
        '\n RMS=' + "{:#.3g}".format(rms * 1e4) + \
        r' $\mathrm{\AA}$\n n$_\mathrm{tot}$=' + str(ntot) + \
        r', n$_\mathrm{bad}$=' + str(nbad)
                  
    axes1.text(0.02, 0.95, label, color='black', ha='left',
               va='top', multialignment='left', transform=axes1.transAxes)
                
    label = 'Not all bad data points may be shown.'
    axes1.text(0.98, 0.95, label, color='black', ha='right',
               va='top', transform=axes1.transAxes)

    
def plot_1dxd_residuals(
        plot_info:dict,
        residuals:npt.ArrayLike,
        residual_orders:npt.ArrayLike,
        residual_columns:npt.ArrayLike,
        orders:npt.ArrayLike,
        goodbad:npt.ArrayLike,
        rms:float,
        dispersion_degree:float | int,
        order_degree:float | int):

    """
    Plots the residuals for a 1DXD wavelength fit in a device independent way

    Parameters
    ----------
    plot_info : dict
        A dictionary with plot parameters.
        
        `"plot_number"` : int, None

        `"figure_size"` : ndarray
            The figure size.

        `"font_size"` : int
            The font size.

        `"spectrum_linewidth"` : float
            The linewidth of the spectrum.

        `"spine_linewidth"` : float
            The linewidth of the plot spines.

        `"scale"` : float, int, optional
    
        `"block"` : bool, optional

    residuals : ndarray

    residual_orders : ndarray
    
    residual_columns : ndarray

    orders : ndarray of int

    goodbad : ndarray of int

    rms : float
    
    dispersion_degree : float, int

    order_degree : float, int

    Returns
    -------
    None
    
    """

    #
    # Check parameters and keywords
    #

    # fmt: off

    check_parameter('plot_1dxd_residuals', 'plot_info', 
                    plot_info, 'dict')

    check_parameter('plot_1dxd_residuals', 'residuals', 
                    residuals, 'ndarray')

    check_parameter('plot_1dxd_residuals', 'residual_orders', 
                    residual_orders, 'ndarray')

    check_parameter('plot_1dxd_residuals', 'residual_columns', 
                    residual_columns, 'ndarray')

    check_parameter('plot_1dxd_residuals', 'orders', 
                    orders, 'ndarray')

    check_parameter('plot_1dxd_residuals', 'goodbad', 
                    goodbad, 'ndarray')

    check_parameter('plot_1dxd_residuals', 'rms', 
                    rms, ['float','int'])

    check_parameter('plot_1dxd_residuals', 'dispersion_degree', 
                    dispersion_degree, 'int')

    check_parameter('plot_1dxd_residuals', 'order_degree', 
                    order_degree, 'int')

    # fmt: on

    #
    # Set the fonts
    #
    
    # removed helvetica - problem for windows OS
    font = {
        'weight' : 'normal',
        'size'   : plot_info['font_size']}
    
    rc('font', **font)

    
    #
    # Create the figure
    #

    fig = pl.figure(num=plot_info['plot_number'], 
                    figsize=plot_info['figure_size']*plot_info['scale'])

    pl.subplots_adjust(
        left=0.1,
        bottom=0.1, 
        right=0.95, 
        top=0.9, 
        hspace=0.2)

    axes1 = fig.add_subplot(211)
    axes2 = fig.add_subplot(212)        

    # Get the colormap set up
            
    norders = len(orders)
    blue = np.linspace(0, 1, num=norders)
    red = 1 - blue
            
    # Get the plot range 
            
    yrange = [-10 * rms * 1e4, 10 * rms * 1e4]
            
    # Get the number of good and bad points for the label

    zgood = goodbad == 1
    ntot = np.sum(zgood)
            
    zbad = goodbad == 0
    nbad = np.sum(zbad)

    # Loop over each order so you can color them properly
            
    for i in range(norders):
        z = residual_orders == orders[i]
                
        # Residual as a function of order number
                
        axes1.axhline(y=0, linestyle='dotted', color='black')

        axes1.plot(residual_orders[z], residuals[z], 'o', 
                   markerfacecolor=(red[i], 0, blue[i]),
                   markeredgecolor='black',
                   markersize=8, alpha=0.8)
        
        axes1.plot(residual_orders[zbad], residuals[zbad], 's',
                   markersize=13, markerfacecolor='none', color='black')
                
        axes1.set(xlabel='Order Number', ylabel=r'Data-Fit ($\mathrm{\AA}$)')
                
        axes1.set_ylim(ymin=yrange[0], ymax=yrange[1])
                
        # residuals as a function of column number 
                
        axes2.axhline(y=0, linestyle='dotted', color='black')

        axes2.plot(residual_columns[z], residuals[z], 'o', 
                   markerfacecolor=(red[i], 0, blue[i]),
                   markeredgecolor='black',
                   markersize=8, alpha=0.8)
        
        axes2.plot(residual_columns[zbad], residuals[zbad], 's',
                   markersize=13, markerfacecolor='none', color='black')
                
        axes2.set(xlabel='Column (pixels)',
                  ylabel=r'Data-Fit ($\mathrm{\AA}$)')
                
        axes2.set_ylim(ymin=yrange[0], ymax=yrange[1])
                
        # Label the fit
                
        label = r'$\lambda$ degree=' + str(dispersion_degree) + \
                '\n order degree=' + str(order_degree) + \
                '\n RMS=' + "{:#.3g}".format(rms * 1e4) + \
                r' $\mathrm{\AA}$\n n$_\mathrm{tot}$=' + str(ntot) + \
                r', n$_\mathrm{bad}$=' + str(nbad)
                  
        axes1.text(0.02, 0.95, label, color='black', ha='left',
                   va='top', multialignment='left', transform=axes1.transAxes)
                
        label = 'Not all bad data points may be shown.'
        axes1.text(0.98, 0.95, label, color='black', ha='right',
                   va='top', transform=axes1.transAxes)    

    # Deal with the tickmarks
        

    axes1.tick_params(right=True, left=True, top=True, bottom=True,
                      which='both', direction='in', width=1.5)
    axes1.tick_params(which='major', length=5)
    axes1.yaxis.set_minor_locator(AutoMinorLocator())

    axes2.xaxis.set_minor_locator(AutoMinorLocator())    
    axes2.tick_params(right=True, left=True, top=True, bottom=True,
                      which='both', direction='in', width=1.5)
    axes2.tick_params(which='minor', length=3)
    axes2.tick_params(which='major', length=5)
    axes2.yaxis.set_minor_locator(AutoMinorLocator())


def plot_find_lines_1dxd( 
        plot_info:dict,
        xspectrum:npt.ArrayLike,
        yspectrum:npt.ArrayLike,
        xline:npt.ArrayLike,
        yline:npt.ArrayLike,
        fit_type:str,
        fit_line:npt.ArrayLike,
        order:int,
        line_wavelength:str,
        line_xguess:float,
        line_goodbad:int,
        line_x:float,
):


    """

    Plot line-finding results in a device independent way

    Parameters
    ----------
    plot_info : dict
        A dictionary with plot parameters.
        
        `"figure_size"` : ndarray
            The figure size.

        `"font_size"` : int
            The font size.

        `"spectrum_linewidth"` : float
            The linewidth of the spectrum.

        `"spine_linewidth"` : float
            The linewidth of the plot spines.

    Returns
    -------



    """

    font = {'weight' : 'normal',
            'size'   : plot_info['font_size']}

    rc('font', **font)
    
    fig, (axes1, axes2) = pl.subplots(
        2, 
        figsize=plot_info['figure_size'],
        constrained_layout=False)

    pl.subplots_adjust(
        left=0.1,
        bottom=0.1, 
        right=0.95, 
        top=0.9, 
        hspace=0.3)




    # Plot the entire spectrum with vertical line for the line
            
    yrange = get_spectra_range(yspectrum,frac=0.1)

    title = 'Order '+str(order)+r': $\lambda$='+line_wavelength+r' $\mu$m'
            
    axes1.step(xspectrum, yspectrum, 'black', where='mid',
               lw=plot_info['spectrum_linewidth'])
    axes1.set_title(title)            
    axes1.set_ylim(ymin=0, ymax=yrange[1])
    axes1.set(xlabel='Column Number (pixels)',ylabel='Intensity')
    axes1.axvline(x=line_xguess, linestyle='solid',color='r')

    # Plot the line itself with fit.
            
    yrange = get_spectra_range(yline,frac=0.1)

    goodbad = 'Good Fit' if line_goodbad == 1 else 'Bad Fit'
            
    axes2.step(xline, yline, 'black', where='mid',
               lw=plot_info['spectrum_linewidth'])
    axes2.set(xlabel='Column Number (pixels)',ylabel='Intensity')
    axes2.axvline(x=line_xguess, linestyle='solid',
                  color='r')
    axes2.axvline(x=line_x, linestyle='solid', color='g')
            
    if type != 'centroid':
        axes2.step(xline, yline, 'g' , where='mid')

    axes2.set_title(goodbad)
            
    axes2.set_ylim(ymin=yrange[0], ymax=yrange[1])

    # change all spines

    for axis in ['top','bottom','left','right']:
        axes1.spines[axis].set_linewidth(plot_info['spine_linewidth'])

    for axis in ['top','bottom','left','right']:
        axes2.spines[axis].set_linewidth(plot_info['spine_linewidth'])

    return fig

    
def plot_spectral_pixelshift(
        plot_number:int,
        figure_size:tuple,
        font_size:tuple,
        xanchor:npt.ArrayLike,
        yanchor:npt.ArrayLike,
        xsource:npt.ArrayLike,
        ysource:npt.ArrayLike,
        lag:npt.ArrayLike,
        xcorrelation:npt.ArrayLike,
        fit_lag:npt.ArrayLike,
        fit_xcorrelation:npt.ArrayLike,
        fit:npt.ArrayLike,
        offset:int | float,
        anchor_label:str='Anchor', 
        source_label:str='Source'):

    """
    Plot the cross correlation results in a device independent way

    Parameters
    ----------
    plot_number : int
        The plot number to pass to matplotlib.  Use None if unknown.

    figure_size : tuple
        A (2, ) tuple giving the plot size in inches.

    font_size : int or float
        The font size.

    xanchor : ndarray
        A (npixel1, ) array of pixel values for the anchor spectrum

    yanchor : ndarray
        A (npixel1, ) array of intensity values for the anchor spectrum

    xsource : ndarray
        A (npixel2, ) array of pixel values for the source spectrum

    ysource : ndarray
        A (npixel2, ) array of intensity values for the source spectrum

    lag : ndarray
        A (npixel3, ) array of lag values for the cross correlation

    xcorrelation : ndarray
        A (npixel3, ) array of cross correlation values.

    fit_lag : ndarray
        A (npixel4, ) array of lag values that were fit

    fit_xcorrelation : ndarray
        A (npixel4, ) array of cross correlation values that were fit

    fit : ndarray
        A (npixel4, ) of fitted cross correlation values

    offset : float or int
        The mean value of the fit


    Returns
    -------
    None
    
    """

    #
    # Normalize each spectrum 
    #
    
    np.divide(ysource, np.median(ysource), out=ysource)
    np.divide(yanchor, np.median(yanchor), out=yanchor)

    #
    # Make the figure
    #

    # Set the fonts

    # removed helvetica - problem for windows OS
    font = {
        'weight' : 'normal',
        'size'   : font_size}

    rc('font', **font)

    # Start the figure
    
    fig = pl.figure(num=plot_number, figsize=figure_size)
    pl.subplots_adjust(left=0.15,
                    bottom=0.1, 
                    right=0.95, 
                    top=0.9, 
                    hspace=0.5)
    
    # Create the spectral plot
    
    axes1 = fig.add_subplot(311)
    
    yrange = get_spectra_range([yanchor, ysource], frac=0.1)

    axes1.margins(x=0)
    axes1.step(xanchor, yanchor, 'black', where='mid')
    axes1.step(xsource, ysource, 'r', where='mid')
    axes1.set_ylim(ymin=yrange[0], ymax=yrange[1])
    axes1.set(xlabel='Column Number', ylabel='Relative Intensity')

    axes1.text(0.95, 0.8, anchor_label, color='black', ha='right',
               transform=axes1.transAxes)

    axes1.text(0.95, 0.7, source_label, color='r', ha='right',
               transform=axes1.transAxes)

    # Deal with the tick marks
    
    axes1.xaxis.set_minor_locator(AutoMinorLocator())    
    axes1.tick_params(right=True, left=True, top=True, bottom=True,
                      which='both', direction='in', width=1.5)
    axes1.tick_params(which='minor', length=3)
    axes1.tick_params(which='major', length=5)
    axes1.yaxis.set_minor_locator(AutoMinorLocator())
    
    # Plot the entire cross correlation results

    axes2 = fig.add_subplot(312)    

    yrange = get_spectra_range(xcorrelation, frac=0.1)

    axes2.margins(x=0)
    axes2.tick_params(axis='x')
    axes2.tick_params(axis='y')
    axes2.set_title('Cross Correlation')
    axes2.step(lag, xcorrelation,color='black', where='mid')
    axes2.set_ylim(ymin=yrange[0], ymax=yrange[1])
    axes2.set(xlabel='Lag (pixels)', ylabel='Relative Intensity')

    # Deal with the tick marks
    
    axes2.xaxis.set_minor_locator(AutoMinorLocator())    
    axes2.tick_params(right=True, left=True, top=True, bottom=True,
                      which='both', direction='in', width=1.5)
    axes2.tick_params(which='minor', length=3)
    axes2.tick_params(which='major', length=5)
    axes2.yaxis.set_minor_locator(AutoMinorLocator())
    
    # Plot a zoom in of the cross correlation and the fit

    axes3 = fig.add_subplot(313)    

    yrange = get_spectra_range([fit_xcorrelation, fit], frac=0.1)

    axes3.margins(x=0)
    axes3.step(fit_lag, fit_xcorrelation, color='black', where='mid')
    axes3.step(fit_lag, fit, 'r', where='mid')
    axes3.set_title('Fit of Cross Correlation')
    axes3.set_ylim(ymin=yrange[0], ymax=yrange[1])

    axes3.set(xlabel='Offset (pixels)', ylabel='Relative Intensity')
    axes3.axvline(x=offset, linestyle='dotted', color='r')

    axes3.text(0.95, 0.8, 'offset=' + "{:.1f}".format(offset) + ' pixels',
               ha='right', c='r', transform=axes3.transAxes)

    # Deal with the tick marks
    
    axes3.xaxis.set_minor_locator(AutoMinorLocator())    
    axes3.tick_params(right=True, left=True, top=True, bottom=True,
                      which='both', direction='in', width=1.5)
    axes3.tick_params(which='minor', length=3)
    axes3.tick_params(which='major', length=5)
    axes3.yaxis.set_minor_locator(AutoMinorLocator())






