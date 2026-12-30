function [stitched,micsPerPixelXY,roiBoxes] = stitchROIs(im,rois,micsPerDegree,maxPixels)
    % Place the ROIs of a ScanImage multi-ROI image at their true locations
    %
    % [stitched,micsPerPixelXY,roiBoxes] = mpqc.tools.stitchROIs(im,rois,micsPerDegree,maxPixels)
    %
    % Purpose
    % ScanImage saves multi-ROI (mROI) images as one tall image, with the ROIs on top of
    % each other in acquisition order and separated by junk lines recorded as the scanners
    % fly between ROIs. This function cuts out the ROIs and places them according to
    % their recorded positions, on a grid with square pixels.
    %
    % Inputs [required]
    % im - 2D mROI image (frames already averaged).
    % rois - ROI geometry structure from sibridge.readTifRois
    % micsPerDegree - microns per degree of scan angle (objectiveResolution in the header).
    %
    % Inputs [optional]
    % maxPixels - The stitched image is downsampled, if needed, so its longest side is no
    %             more than this many pixels. inf (no downsampling) by default.
    %
    % Outputs
    % stitched - 2D image. Areas not covered by a ROI are NaN. Overlapping ROIs are averaged.
    % micsPerPixelXY - number of microns per pixel in the stitched image.
    % roiBoxes - n by 4 matrix of ROI locations in the stitched image, in pixels. Each row
    %            is [x,y,width,height], as used by the rectangle command.
    %
    % See also
    % sibridge.readTifRois, mpqc.plot.uniform_slide


    if nargin<4 || isempty(maxPixels)
        maxPixels = inf;
    end

    if isempty(rois)
        error('mpqc:stitchROIs:noROIs', 'No enabled imaging ROIs found.')
    end

    if any([rois.rotationDegrees])
        error('mpqc:stitchROIs:rotatedROIs', 'Rotated ROIs are not supported.')
    end

    centers = vertcat(rois.centerXY);
    sizes = vertcat(rois.sizeXY);
    nPixels = vertcat(rois.pixelResolutionXY);
    nRois = length(rois);

    % Work out the number of fly-to lines from the image size. This avoids having to know how
    % ScanImage rounds flytoTimePerScanfield to a whole (and sometimes even) number of lines.
    flyToLines = 0;
    spareLines = size(im,1) - sum(nPixels(:,2));
    if nRois>1
        flyToLines = spareLines/(nRois-1);
    end

    if spareLines<0 || mod(flyToLines,1)~=0 || (nRois==1 && spareLines>0) || ...
            any(nPixels(:,1)~=size(im,2))
        error('mpqc:stitchROIs:sizeMismatch', ...
            'The %d by %d image does not match the %d ROIs described in its metadata.', ...
            size(im,1), size(im,2), nRois)
    end

    % Edges of each ROI in degrees with respect to the top left of the stitched image
    topLeft = centers - sizes/2;
    origin = min(topLeft,[],1);
    topLeft = topLeft - origin;
    bottomRight = topLeft + sizes;

    % Use the finest pixel size in the data unless this makes the image too large
    degPerPixel = min(sizes(:)./nPixels(:));
    degPerPixel = max(degPerPixel, max(bottomRight(:))/maxPixels);
    micsPerPixelXY = degPerPixel * micsPerDegree;

    % Rounding edges (not sizes) means abutting ROIs have no gap between them
    firstPixel = round(topLeft/degPerPixel) + 1;
    lastPixel = max(round(bottomRight/degPerPixel), firstPixel);

    total = zeros(max(lastPixel(:,2)), max(lastPixel(:,1)));
    nSamples = zeros(size(total));
    roiBoxes = zeros(nRois,4);

    startLine = 1;
    for ii = 1:nRois
        roiImage = double(im(startLine:startLine+nPixels(ii,2)-1, :));
        startLine = startLine + nPixels(ii,2) + flyToLines;

        cols = firstPixel(ii,1):lastPixel(ii,1);
        rows = firstPixel(ii,2):lastPixel(ii,2);

        total(rows,cols) = total(rows,cols) + imresize(roiImage, [length(rows),length(cols)]);
        nSamples(rows,cols) = nSamples(rows,cols) + 1;

        roiBoxes(ii,:) = [cols(1)-0.5, rows(1)-0.5, length(cols), length(rows)];
    end

    stitched = total./nSamples; % 0/0 gives NaN where there is no ROI
end
