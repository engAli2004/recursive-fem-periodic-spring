function r = relDiff(a, b)
%RELDIFF  Largest difference between a and b, relative to the largest value of b
r = max(abs(a(:) - b(:))) / max(abs(b(:)));
end
