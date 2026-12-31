function rois = readTifRois(fname)
    % Return the geometry of the imaging ROIs stored in a ScanImage TIFF
    %
    % rois = sibridge.readTifRois(fname)
    %
    % Purpose
    % ScanImage stores the imaging ROI group as JSON in the TIFF "Artist" tag. This
    % function returns the position and size of each enabled ROI, in the order in which
    % they were acquired. This is needed to make sense of multi-ROI (mROI) images, where
    % the ROIs are saved on top of each other in one tall image.
    %
    % Inputs
    % fname - relative or absolute path to a ScanImage TIFF stack on disk
    %
    % Outputs
    % rois - structure array with one element per enabled ROI. Empty if the file contains
    %        no ROI data. Fields:
    %   centerXY - ROI centre in degrees of scan angle [x,y]
    %   sizeXY - ROI size in degrees of scan angle [x,y]
    %   pixelResolutionXY - number of pixels along [x,y]
    %   rotationDegrees - rotation of the ROI
    %
    % NOTE: if a ROI is defined at multiple depths, only the first depth is returned.
    %
    % See also
    % sibridge.readTifHeader, mpqc.tools.stitchROIs


    rois = struct('centerXY',{},'sizeXY',{},'pixelResolutionXY',{},'rotationDegrees',{});

    tmp = imfinfo(fname);
    if ~isfield(tmp,'Artist') || isempty(tmp(1).Artist)
        return
    end

    roiData = jsondecode(tmp(1).Artist);
    if ~isfield(roiData,'RoiGroups') || ~isfield(roiData.RoiGroups,'imagingRoiGroup')
        return
    end

    allRois = toCell(roiData.RoiGroups.imagingRoiGroup.rois);

    for ii = 1:length(allRois)
        scanfields = toCell(allRois{ii}.scanfields);
        if ~allRois{ii}.enable || isempty(scanfields)
            continue
        end
        sf = scanfields{1};

        n = length(rois)+1;
        rois(n).centerXY = sf.centerXY(:)';
        rois(n).sizeXY = sf.sizeXY(:)';
        rois(n).pixelResolutionXY = sf.pixelResolutionXY(:)';
        rois(n).rotationDegrees = sf.rotationDegrees;
    end
end


function out = toCell(in)
    % jsondecode returns a cell array if elements have different fields and a
    % structure array otherwise. Always work with a cell array.
    if iscell(in)
        out = in;
    else
        out = num2cell(in);
    end
end
