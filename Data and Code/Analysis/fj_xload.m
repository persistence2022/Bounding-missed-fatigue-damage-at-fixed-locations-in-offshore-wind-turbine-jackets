function [L,t]=fj_xload(settings,number)
seed=settings.rng_seeds(number);angle=settings.angles_deg(number);
state=rng;restore=onCleanup(@()rng(state));rng(seed,'twister');
t=(0:settings.sample_s:settings.time_s)';
frequency=[.031 .077 .114 .199 .266 .321 .480 .703 .815 1.315 1.580 2.023];
phase=2*pi*rand(1,numel(frequency));
y=sin(2*pi*t*frequency+phase);p=(1+.18*y(:,1)).*(y(:,3)+.41*y(:,5)+.20*y(:,9));
q=y(:,4)+.36*y(:,8)+.16*y(:,10);
F=[.85*p+.21*y(:,7),.35*q+.15*y(:,2),.28*y(:,6)+.12*y(:,11)+.07*y(:,2)];
M=[-.29*q+.11*y(:,8)+.13*y(:,2),.84*p+.24*y(:,6)+.14*y(:,10),.085*y(:,12)+.045*y(:,4)];
R=[cosd(angle),sind(angle),0;-sind(angle),cosd(angle),0;0,0,1];
L=[F*R*1e6 M*R*1e8];assert(rank(L-mean(L))==6)
end
