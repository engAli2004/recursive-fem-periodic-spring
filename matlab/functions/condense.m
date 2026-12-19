function Kc = condense(K, keep)
%CONDENSE  Static condensation: keep the DOFs 'keep', eliminate all the others
%  (valid when no external load acts on the eliminated DOFs)
%  Kc = K_BB - K_BI * K_II^-1 * K_IB
drop = setdiff((1:size(K,1))', keep(:));
Kc = K(keep,keep) - K(keep,drop) * (K(drop,drop) \ K(drop,keep));
Kc = full((Kc + Kc')/2);                % remove round-off asymmetry
end
