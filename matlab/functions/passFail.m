function s = passFail(value, tol)
%PASSFAIL  'PASS' if value < tol, otherwise 'FAIL'
if value < tol, s = 'PASS'; else, s = 'FAIL'; end
end
