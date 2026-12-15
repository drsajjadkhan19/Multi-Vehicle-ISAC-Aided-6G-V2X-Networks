function y = normcdf_local(x)
%NORMCDF_LOCAL  Standard normal CDF (no toolbox required).
y = 0.5*erfc(-x/sqrt(2));
end
