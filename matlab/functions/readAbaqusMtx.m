function [K, keys] = readAbaqusMtx(fileName)
%READABAQUSMTX  Stiffness matrix written by Abaqus (*Matrix Output, format=matrix input)
%  Each line: rowNode, rowDir, colNode, colDir, value  (only one triangle is written)
%  keys(i,:) = [node, direction] of row i of K   (negative node = CPS4I internal mode)
fileName = abqFile(fileName);
fid = fopen(fileName, 'r');
if fid < 0, error('Cannot open %s', fileName); end
C = textscan(fid, '%f %f %f %f %f', 'Delimiter', ',');
fclose(fid);
data = [C{:}];
keys = unique([data(:,1:2); data(:,3:4)], 'rows');
[~, r] = ismember(data(:,1:2), keys, 'rows');
[~, c] = ismember(data(:,3:4), keys, 'rows');
n = size(keys, 1);
K = full(sparse(r, c, data(:,5), n, n));
K = K + K.' - diag(diag(K));            % complete the symmetric matrix
end
