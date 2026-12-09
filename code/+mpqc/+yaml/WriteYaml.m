function result = WriteYaml(filename,data)
    % Write a MATLAB variable to a YAML file
    %
    % function result = mpqc.yaml.WriteYaml(filename,data)
    %
    % Purpose
    % Write data to a YAML file. This is pure MATLAB, so there are no Java class path
    % problems. A collection that contains only scalar values is written on one line,
    % e.g. {X: 1.0, Y: 2.0}. Other collections are written one item per line.
    %
    % Inputs
    % filename - path to the file to write. If empty, nothing is written and the YAML
    %            is returned as a string instead.
    % data - structure, cell array, numeric, logical, or character array. Empty values
    %        are written as []. Column vectors and matrices are written row by row.
    %
    % Outputs
    % result - the YAML string if filename is empty. Otherwise empty.
    %
    % Also see:
    %  mpqc.yaml.ReadYaml


    % Describe the data as a tree then turn the tree into lines of text
    node = toNode(data);

    if strcmp(node.type,'scalar')
        outputLines = {scalarText(node,false)};
    elseif isFlow(node)
        outputLines = {flowText(node,0,2)};
    else
        outputLines = blockLines(node,0);
    end

    % Use the line endings of this operating system
    output = [strjoin(outputLines,newline), newline];
    if ispc
        output = strrep(output,newline,sprintf('\r\n'));
    end


    % Either return the string or write it to disk
    result = [];
    if isempty(filename)
        result = output;
        return
    end

    fid = fopen(filename,'w','n','UTF-8');
    if fid<0
        error('mpqc:yaml:write','Can not open %s for writing',filename)
    end
    fwrite(fid,output,'char');
    fclose(fid);

end %WriteYaml



%% LOCAL FUNCTIONS FOLLOW
% Convert the data into a tree of nodes

function node = toNode(data)
    % Convert a MATLAB variable into a tree of nodes
    %
    % function node = toNode(data)
    %
    % Purpose
    % Before writing any text we describe the data as a tree. Each node is a scalar, a
    % sequence, or a mapping. Works recursively.
    %
    % Inputs
    % data - the variable to convert
    %
    % Outputs
    % node - structure with fields: type, value (scalars), keys (mappings), and items

    node = struct('type','seq', 'value',[], 'keys',[], 'items',[]);
    node.items = {}; % By default we have an empty sequence

    if isa(data,'string') && isscalar(data)
        data = char(data);
    end

    if ~(ischar(data) || iscell(data) || isstruct(data) || isnumeric(data) || islogical(data))
        error('mpqc:yaml:write','Cannot handle type: %s',class(data))
    end

    % Decide what sort of node this is
    if isstruct(data) && isscalar(data)
        node.type = 'map';
        node.keys = fieldnames(data);
        node.items = cellfun(@(f) toNode(data.(f)), node.keys, 'UniformOutput', false);
    elseif isempty(data)
        return %An empty sequence
    elseif ischar(data) || (~iscell(data) && isscalar(data))
        node.type = 'scalar';
        node.value = data;
    elseif ndims(data)>2
        error('mpqc:yaml:write','Cannot handle arrays with more than two dimensions')
    elseif size(data,1)==1
        node.items = cell(1,size(data,2));
        for ii=1:size(data,2)
            node.items{ii} = toNode(element(data,ii));
        end
    else
        % Column vectors and matrices are written as a sequence of rows
        node.items = cell(1,size(data,1));
        for ii=1:size(data,1)
            thisRow = data(ii,:);
            if iscell(thisRow) && isscalar(thisRow) && iscell(thisRow{1})
                thisRow = thisRow{1};
            end
            node.items{ii} = rowNode(thisRow);
        end
    end
end % toNode


% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
function node = rowNode(thisRow)
    % Convert one row of a matrix into a sequence node
    %
    % A row is always a sequence, even if it has only one element.

    node = struct('type','seq', 'value',[], 'keys',[], 'items',[]);
    node.items = cell(1,length(thisRow));
    for ii=1:length(thisRow)
        node.items{ii} = toNode(element(thisRow,ii));
    end
end % rowNode


% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
function out = element(data,index)
    % Return one element of either a cell array or an ordinary array

    if iscell(data)
        out = data{index};
    else
        out = data(index);
    end
end % element



%% Convert the tree of nodes to text

function tf = isFlow(node)
    % Can this collection be written on one line? True if it contains only scalars.

    tf = all(cellfun(@(x) strcmp(x.type,'scalar'), node.items));
end % isFlow


% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
function out = blockLines(node,indent)
    % Make the text for a collection that has one item per line
    %
    % function out = blockLines(node,indent)
    %
    % Inputs
    % node - a mapping or sequence node
    % indent - number of spaces before each line
    %
    % Outputs
    % out - cell array of character arrays: one per line

    out = {};
    pad = repmat(' ',1,indent);

    % Loop through the items, adding one or more lines for each
    for ii=1:length(node.items)
        child = node.items{ii};

        if strcmp(node.type,'map')
            prefix = [pad, stringText(node.keys{ii},false), ':'];

            if strcmp(child.type,'scalar')
                out{end+1} = [prefix, ' ', scalarText(child,false)];
            elseif isFlow(child)
                out{end+1} = [prefix, ' ', flowText(child,length(prefix)+1,indent+2)];
            else
                childIndent = indent;
                if strcmp(child.type,'map')
                    childIndent = indent+2;
                end
                out = [out, {prefix}, blockLines(child,childIndent)];
            end

        else
            prefix = [pad,'- '];

            if strcmp(child.type,'scalar')
                out{end+1} = [prefix, scalarText(child,false)];
            elseif isFlow(child)
                out{end+1} = [prefix, flowText(child,length(prefix),indent+2)];
            else
                % The first line of the nested collection goes after the dash
                childLines = blockLines(child,indent+2);
                childLines{1} = [prefix, childLines{1}(indent+3:end)];
                out = [out, childLines];
            end
        end
    end %for
end % blockLines


% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
function out = flowText(node,startColumn,indent)
    % Make the text for a collection written as [a, b] or {a: 1, b: 2}
    %
    % function out = flowText(node,startColumn,indent)
    %
    % Purpose
    % We wrap lines that grow beyond 80 characters.
    %
    % Inputs
    % node - a mapping or sequence node containing only scalars
    % startColumn - the column at which the opening bracket will be placed
    % indent - number of spaces before any wrapped lines
    %
    % Outputs
    % out - character array

    maxWidth = 80;
    isMapping = strcmp(node.type,'map');

    if isMapping
        out = '{';
        closer = '}';
    else
        out = '[';
        closer = ']';
    end
    thisColumn = startColumn+1; % Keep track of how long the line has become

    for ii=1:length(node.items)
        item = scalarText(node.items{ii},true);
        if isMapping
            item = [stringText(node.keys{ii},true), ': ', item];
        end

        if ii>1
            out(end+1) = ',';
            thisColumn = thisColumn+1;
        end

        if thisColumn>maxWidth
            out = [out, newline, repmat(' ',1,indent)];
            thisColumn = indent;
        elseif ii>1
            out(end+1) = ' ';
            thisColumn = thisColumn+1;
        end

        out = [out,item];
        thisColumn = thisColumn+length(item);
    end %for

    out(end+1) = closer;
end % flowText


% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
function out = scalarText(node,inFlow)
    % Convert a scalar node into text

    value = node.value;

    if ischar(value)
        if size(value,1)~=1
            error('mpqc:yaml:write','Cannot handle multi-row character arrays')
        end
        out = stringText(value,inFlow);
    elseif islogical(value)
        words = {'false','true'};
        out = words{value+1};
    elseif isinteger(value)
        out = sprintf('%d',value);
    else
        out = numberText(double(value));
    end
end % scalarText


% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
function out = numberText(x)
    % Convert a double into text
    %
    % function out = numberText(x)
    %
    % Purpose
    % We use the fewest digits that read back as the same value. Whole numbers keep a
    % ".0" and very large or small numbers use an exponent, as the old writer did.
    %
    % Inputs
    % x - scalar double
    %
    % Outputs
    % out - character array

    if isnan(x)
        out = '.NaN';
        return
    elseif isinf(x)
        out = '.inf';
        if x<0
            out = '-.inf';
        end
        return
    elseif x==0
        out = '0.0';
        return
    end

    % Increase the number of digits until we get back exactly the same number
    for nDigits=1:17
        str = sprintf('%.*e',nDigits-1,x);
        if str2double(str)==x
            break
        end
    end

    % Split into mantissa and exponent so we can choose how to display it
    parts = strsplit(str,'e');
    mantissa = regexprep(parts{1},'(\.\d*?)0+$','$1');
    mantissa = regexprep(mantissa,'\.$','');
    exponent = str2double(parts{2});

    if exponent>=-3 && exponent<7
        out = sprintf('%.*f', max(nDigits-1-exponent,1), x);
        out = regexprep(out,'(\.\d+?)0+$','$1');
    else
        if ~any(mantissa=='.')
            mantissa = [mantissa,'.0'];
        end
        out = sprintf('%sE%d',mantissa,exponent);
    end
end % numberText


% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
function out = stringText(str,inFlow)
    % Convert a string into text, quoting it only if necessary
    %
    % function out = stringText(str,inFlow)
    %
    % Purpose
    % A string needs quotes if it would not otherwise be read back as the same string.
    % e.g. '12' would be read as a number.
    %
    % Inputs
    % str - character array
    % inFlow - true if the string will be placed inside [] or {}
    %
    % Outputs
    % out - character array

    if any(str<32 | str==127)
        % Control characters need a double quoted string with escapes
        out = strrep(str,'\','\\');
        out = strrep(out,'"','\"');
        out = strrep(out,newline,'\n');
        out = strrep(out,char(13),'\r');
        out = strrep(out,char(9),'\t');
        for c = unique(out(out<32 | out==127))
            out = strrep(out,c,sprintf('\\x%02X',double(c)));
        end
        out = ['"',out,'"'];
        return
    end

    % YAML would treat something like 2020-01-02 as a date
    isDate = ~isempty(regexp(str,'^\d{4}-\d\d?-\d\d?($|[Tt \t])','once'));

    needsQuotes = isempty(str) || ...
        ~ischar(resolveScalar(str)) || ...
        isDate || ...
        any(strcmp(str,{'<<','='})) || ...
        str(1)==' ' || str(end)==' ' || str(end)==':' || ...
        any(str(1)==',[]{}#&*!|>''"%@`') || ...
        ~isempty(regexp(str,'^([-?:]( |$)|---|\.\.\.)|: | #','once')) || ...
        (inFlow && any(ismember(str,',?[]{}:')));

    if needsQuotes
        out = ['''', strrep(str,'''',''''''), ''''];
    else
        out = str;
    end
end % stringText
