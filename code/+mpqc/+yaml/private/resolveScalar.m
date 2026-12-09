function out = resolveScalar(str)
    % Convert the text of an unquoted YAML scalar to a MATLAB value
    %
    % function out = resolveScalar(str)
    %
    % Purpose
    % Applies the YAML 1.1 typing rules to an unquoted scalar. Quoted scalars are
    % always strings and must not be passed to this function.
    %
    % Inputs
    % str - character array
    %
    % Outputs
    % out - [] for a null, a logical, a double, or the input string. Dates are not
    %       converted: they are returned as strings.


    % Work through the possible types. The order matters: e.g. "012" is octal, so we
    % must check for that before checking for ordinary numbers.
    if isempty(str) || any(strcmp(str,{'~','null','Null','NULL'}))
        out = [];
    elseif any(strcmp(str,{'true','True','TRUE','yes','Yes','YES','on','On','ON'}))
        out = true;
    elseif any(strcmp(str,{'false','False','FALSE','no','No','NO','off','Off','OFF'}))
        out = false;
    elseif any(strcmp(str,{'.nan','.NaN','.NAN'}))
        out = NaN;
    elseif isMatch('[-+]?\.(inf|Inf|INF)')
        out = Inf;
        if str(1)=='-'
            out = -Inf;
        end
    elseif isMatch('[-+]?0b[01_]+')
        out = fromBase(2,'0b');
    elseif isMatch('[-+]?0x[0-9a-fA-F_]+')
        out = fromBase(16,'0x');
    elseif isMatch('[-+]?0[0-7_]+')
        out = fromBase(8,'0');
    elseif isMatch('[-+]?[0-9][0-9_]*(:[0-5]?[0-9])+(\.[0-9_]*)?')
        % Base 60, e.g. 20:30 is 1230
        parts = str2double(strsplit(regexprep(str,'[-+_]',''),':'));
        out = signOfStr * polyval(parts,60);
    elseif isMatch('[-+]?([0-9][0-9_]*(\.[0-9_]*)?|\.[0-9_]+)([eE][-+]?[0-9]+)?')
        out = str2double(strrep(str,'_',''));
    else
        out = str; % It is just a string
    end


    %% LOCAL FUNCTIONS FOLLOW
    function tf = isMatch(expression)
        % Does the whole string match this regular expression?

        tf = ~isempty(regexp(str,['^(',expression,')$'],'once'));
    end % isMatch

    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    function s = signOfStr
        % Return -1 if the string starts with a minus sign and 1 otherwise

        s = 1;
        if str(1)=='-'
            s = -1;
        end
    end % signOfStr

    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    function n = fromBase(base,prefix)
        % Convert a binary, octal, or hexadecimal string to a number

        digits = regexprep(str,['^[-+]?',prefix,'|_'],'');
        digits = strrep(digits,'_','');
        n = signOfStr * base2dec(digits,base);
    end % fromBase

end
