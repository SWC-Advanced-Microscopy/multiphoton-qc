function uniform_slide(im,micsPerPixelXY,hFig,varargin)
    % Render the uniform slide field homogeneity plots into a figure
    %
    % mpqc.plot.renderer.uniform_slide(im,micsPerPixelXY,hFig,'param1','val1',...)
    %
    % Purpose
    % Does the actual plotting of field homogeneity from a uniform fluorescent
    % slide image. This renderer is shared by mpqc.plot.uniform_slide, which
    % feeds it data from a saved TIFF, and mpqc.interfaces.UniformSlideLive,
    % which feeds it live data from ScanImage. It contains no data loading or
    % acquisition logic: it just draws.
    %
    % The figure is cleared and re-drawn on each call, so it is safe to call
    % repeatedly on the same figure to produce a live updating view. The
    % figure is drawn to without stealing focus.
    %
    % Inputs [required]
    % im - 2D image of the uniform slide (frames already averaged). Need not be square.
    %      NaNs indicate gaps between ROIs, in which case roiBoxes must be supplied.
    % micsPerPixelXY - number of microns per pixel in X/Y.
    % hFig - handle of the figure to draw into.
    %
    % Inputs [optional param/val pairs]
    % overlayZoom - Vector indicating which zoom values to overlay as boxes.
    %               A reasonable selection chosen by default.
    % crossSections - Which directions the image cross-sections should run. 'diagonal' or 'scanner'.
    %              If 'scanner', the lines run through the centre parallel with the scan axes.
    %              This is the default. If 'diagonal' they run from the image corners, which are the
    %              darkest parts of the field of view.
    % roiBoxes - n by 4 matrix of ROI borders. Each row is [x,y,width,height] in pixels. The
    %            borders are overlaid and each ROI is smoothed separately. Empty by default.
    %            See mpqc.tools.stitchROIs
    %
    % Outputs
    % none
    %
    % See also
    % mpqc.plot.uniform_slide, mpqc.interfaces.UniformSlideLive
    %
    % Rob Campbell, SWC AMF


    %Parse optional arguments
    params = inputParser;
    params.CaseSensitive = false;
    params.addParamValue('overlayZoom', [1.2,2,4], @(x) isnumeric(x) && isscalar(x) || isvector(x) || isempty(x));
    params.addParamValue('crossSections', 'scanner', @(x) isstr(x) && (strcmpi(x,'scanner') || strcmpi(x,'diagonal')));
    params.addParamValue('roiBoxes', [], @(x) isnumeric(x) && (isempty(x) || size(x,2)==4));
    params.parse(varargin{:});

    overlayZoom = params.Results.overlayZoom;
    crossSections = params.Results.crossSections;
    roiBoxes = params.Results.roiBoxes;


    % Make the target figure current without stealing focus, then wipe it
    set(0,'CurrentFigure',hFig)
    clf(hFig)

    subplot(1,2,1)
    plotData = double(im);
    [nRows,nCols] = size(plotData);

    noData = isnan(plotData);

    % Smooth it a bit before plotting. Contours and cross sections are further
    % smoothed on top of this (see below). ROIs are smoothed separately so that pixels are
    % not mixed across ROI borders or with gaps. Without ROIs, the whole image is smoothed.
    smoothBoxes = roiBoxes;
    if isempty(smoothBoxes)
        smoothBoxes = [0.5,0.5,nCols,nRows];
    end

    fSize = round(min(nRows,nCols)/10);
    rawData = plotData;
    plotData = nan(nRows,nCols);
    for ii=1:size(smoothBoxes,1)
        cols = smoothBoxes(ii,1) + 0.5 + (0:smoothBoxes(ii,3)-1);
        rows = smoothBoxes(ii,2) + 0.5 + (0:smoothBoxes(ii,4)-1);
        plotData(rows,cols) = smoothImage(rawData(rows,cols),fSize);
    end

    % Normalise (any offset in the data is removed here)
    plotData = plotData-min(plotData(:));
    plotData = plotData/max(plotData(:));



    hIm = imagesc(plotData);
    if any(noData(:))
        hIm.AlphaData = ~noData;
        set(gca,'Color',[0.3,0.3,0.5]) % So missing data do not look like dark data
    end
    axis equal tight
    colormap gray

    mpqc.tools.add_scale_axis_tick_labels(gca,micsPerPixelXY)

    hold on
    nContours = 10;
    contour(plotData, 0:1/nContours:1, 'Color', [0.95,0.95,1], 'linewidth', 1)
    color_tmp = gray(nContours);
    colormap(color_tmp)


    % Add diagonal lines which we will use later to associate with the next plot
    switch crossSections
        case 'diagonal'
            plot([1,nCols], [1,nRows], '-r', 'linewidth',2)
            plot([1,nCols], [nRows,1], '-c', 'linewidth',2)
        case 'scanner'
            plot([1,nCols], [nRows/2,nRows/2], '-r', 'linewidth',2) %Y
            plot([nCols/2,nCols/2], [1,nRows], '-c', 'linewidth',2) %X
    end

    % Show the borders of the ROIs in multi-ROI data
    for ii=1:size(roiBoxes,1)
        rectangle('Position', roiBoxes(ii,:), 'EdgeColor', [1,0.6,0], 'LineStyle', '--')
    end


    % Diagnostic/extra information feature: show boxes indicating the FOV
    % at different zooms.
    if ~isempty(overlayZoom)

        zoom_cols = parula(length(overlayZoom));

        for ii=1:length(overlayZoom)
            newSize = [nCols,nRows]/overlayZoom(ii);
            offset = ([nCols,nRows]-newSize)/2;
            r(ii) = rectangle('Position', [offset,newSize], ...
                                'EdgeColor', zoom_cols(ii,:));
            text_zoom(ii) = text(offset(1)+1,offset(2)+4, ...
                            sprintf('Zoom %0.1f', overlayZoom(ii)), ...
                            'Color', zoom_cols(ii,:), ...
                            'FontSize',12, ...
                            'FontWeight','Bold');
        end

    end

    hold off
    set(gca,'FontSize',12)


    % Plot intensity cross-sections along the red/cyan lines
    subplot(1,2,2)

    switch crossSections
        case 'diagonal'
            % Step along the longer side so that no pixels are skipped
            nPoints = max(nRows,nCols);
            rowInd = round(linspace(1,nRows,nPoints));
            colInd = round(linspace(1,nCols,nPoints));
            micsPerDataPoint = micsPerPixelXY * hypot(nRows-1,nCols-1)/(nPoints-1);

            yData = plotData(sub2ind([nRows,nCols],rowInd,colInd));
            xData = (1:length(yData)) * micsPerDataPoint;
            xData = xData - mean(xData);

            hXsection1 = plot(xData,yData,'-r','linewidth',2);

            hold on

            yData = plotData(sub2ind([nRows,nCols],fliplr(rowInd),colInd));

            hXsection2 = plot(xData,yData,'-c','linewidth',2);

        case 'scanner'
            micsPerDataPoint = micsPerPixelXY;

            xSectionX = plotData(:, round(nCols/2));
            xSectionY = plotData(round(nRows/2),:);

            xData = (1:length(xSectionY)) * micsPerDataPoint;
            xData = xData - mean(xData);
            hXsection1 = plot(xData,xSectionY,'-r','linewidth',2);
            hold on
            xDataX = (1:length(xSectionX)) * micsPerDataPoint;
            xDataX = xDataX - mean(xDataX);
            hXsection2 = plot(xDataX,xSectionX,'-c','linewidth',2);
    end


    % The cross-sections have different lengths if the image is not square
    xLimits = max(abs([hXsection1.XData,hXsection2.XData])) * [-1,1];
    xlim(xLimits)
    ylim([0,1])

    % Add tick labels
    xticks = round(linspace(xLimits(1)+0.5,xLimits(2)-0.5,5));
    set(gca, 'Xtick', xticks)
    grid on

    xlabel('microns')
    ylabel('normalized intensity')

    % Overlay lines corresponding with the zooms
    if ~isempty(overlayZoom)
        imSizeInMicrons = length(xData)*micsPerDataPoint;
        L = length(hXsection1.XData);
        for ii=1:length(overlayZoom)
            thisZoom = imSizeInMicrons / overlayZoom(ii);
            newSize = L/overlayZoom(ii);
            offset = (L-newSize)/2;
            plot([thisZoom/2,thisZoom/2], ylim, 'Color', zoom_cols(ii,:))
            plot(-[thisZoom/2,thisZoom/2], ylim, 'Color', zoom_cols(ii,:))
        end
    end

    % Tweak plot properties
    set(gca,'Color',[1,1,1]*0.7, ...
        'FontSize',12)

    set(hFig,'InvertHardcopy','off', 'Color','w')

    % Nicely scale the plot window so the two figures are sized well with
    % respect to each other. Do this only on the first render into this
    % figure so we do not fight the user if they resize a live view.
    if ~isappdata(hFig,'mpqc_renderer_uniform_slide_sized')
        hFig.Position(3) = hFig.Position(4)*2.3;
        setappdata(hFig,'mpqc_renderer_uniform_slide_sized',true)
    end
end


function im = smoothImage(im,fSize)
    % Heavily smooth an image using a median filter fSize pixels wide
    imSize = size(im);

    % The imresize along rows removes artifacts caused by amplifier ringing
    im = imresize(im,[round(imSize(1)*0.75), imSize(2)]);
    im = imresize(im,imSize);

    fSize = max(1,min([fSize,imSize])); % The filter can not be larger than the image
    im = medfilt2(im,[fSize,fSize],'symmetric');
end
