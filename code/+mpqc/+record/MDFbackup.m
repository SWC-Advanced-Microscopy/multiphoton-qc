function targetFile = MDFbackup
    % Saves a backup of the machine data file.
    %
    % targetFile = mpqc.record.MDFbackup
    %
    % Purpose
    % To create a backup or version controlled copy of the machine data file (MDF).
    % ScanImage saves a new version with no backup produced each time it is opened.
    % This can be problematic if there are any issues with the NI DAQ or VDAQ and
    % wiring placements are lost. The copy is saved in today's data directory with
    % a timestamp added to the file name.
    %
    % Note: ScanImage must be open.
    %
    % Outputs
    % targetFile - full path to the backup. Empty if no backup was made.
    %
    %
    % Isabell Whiteley, SWC AMF, initial commit 2026

    targetFile = [];

    % The MDF location comes from ScanImage, so it must be running
    hSI = sibridge.getSIobject;
    if isempty(hSI)
        return
    end

    saveDir = mpqc.tools.makeTodaysDataDirectory;
    if isempty(saveDir)
        return
    end

    % Find the MDF
    MDFlocationPath = most.MachineDataFile.getInstance.fileName;

    [~,name,ext] = fileparts(MDFlocationPath);
    targetFile = fullfile(saveDir, sprintf('%s_%s%s', name, datestr(now,'yyyymmdd_HHMMSS'), ext));

    [status,msg] = copyfile(MDFlocationPath, targetFile);
    if ~status
        fprintf('Failed to back up machine data file: %s\n', msg)
        targetFile = [];
        return
    end

    fprintf('Machine data file backed up to %s\n', targetFile)

end % MDFbackup
