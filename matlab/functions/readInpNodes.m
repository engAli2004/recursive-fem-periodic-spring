function [lbl, XYA] = readInpNodes(fileName)
%READINPNODES  Node labels and coordinates from an Abaqus input file
%  (if the file has several *Node blocks, the largest one is used)
fileName = abqFile(fileName);
lines = strtrim(splitlines(fileread(fileName)));
isKey = startsWith(lines, '*') & ~startsWith(lines, '**');
starts = find(strcmpi(lines, '*Node'));
lbl = [];  XYA = [];
for iN = starts'
    iNend = iN + find(isKey(iN+1:end), 1) - 1;
    nd = str2double(split(lines(iN+1:iNend), ','));
    if size(nd, 1) > numel(lbl)
        lbl = nd(:,1);  XYA = nd(:,2:3);
    end
end
end
