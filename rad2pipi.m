function y = rad2pipi(angle);

% convert angle in rad to the interval <-pi pi> 
r = rem(angle+sign(angle)*pi,2*pi);
s = sign(sign(angle) + 2*(sign(abs(rem(angle+pi,2*pi)/(2*pi)))-1));
% s = sign(angle);

y = r - s*pi;
