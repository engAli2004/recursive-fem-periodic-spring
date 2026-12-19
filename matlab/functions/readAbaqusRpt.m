function abq = readAbaqusRpt(fileName, nNode)
%READABAQUSRPT  Abaqus report (Unique Nodal: RF1 RF2 U1 U2) -> abq(label,:) = [RF1 RF2 U1 U2]
fileName = abqFile(fileName);
abq = nan(nNode, 4);
rl  = splitlines(fileread(fileName));
hdr = find(contains(rl, 'U.U1'), 1, 'last');          % last table in the file
hdrTok = strsplit(strtrim(rl{hdr}));
hdrTok(strcmp(hdrTok, 'Label')) = [];                 % 'Node Label' is one column
want = {'RF.RF1', 'RF.RF2', 'U.U1', 'U.U2'};
col = zeros(1,4);
for k = 1:4
    j = find(strcmp(hdrTok, want{k}), 1);
    if isempty(j), error('Column %s not found in %s', want{k}, fileName); end
    col(k) = j;
end
for i = hdr+1:numel(rl)
    tok = strsplit(strtrim(rl{i}));
    if numel(tok) ~= numel(hdrTok), continue; end
    v = str2double(tok);
    if any(isnan(v)), continue; end
    n = v(1);
    if n >= 1 && n <= nNode && n == round(n), abq(n,:) = v(col); end
end
end
