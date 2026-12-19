function [KN, nMerge] = recursiveMatrix(Kc, N)
%RECURSIVEMATRIX  12 x 12 matrix of N cells by doubling: 1 -> 2 -> 4 -> 8 ...
%  Blocks of 1, 2, 4 ... cells (P = merge(P, P)) are combined according to the
%  binary digits of N (example: 6 = 4 + 2). N = 2^p needs only p merges.
KN = [];   P = Kc;   nMerge = 0;
while N > 0
    if mod(N, 2) == 1
        if isempty(KN), KN = P; else, KN = mergeBlocks(KN, P); nMerge = nMerge + 1; end
    end
    N = floor(N/2);
    if N > 0, P = mergeBlocks(P, P); nMerge = nMerge + 1; end
end
end
