function fj_save_field(d,L,F)
out=d.dest;if ~isfolder(out),mkdir(out);end
g=d.g;ns=size(F.He,3);N=g*ns;
j=(1:N)';section=ceil(j/g);h=mod(j-1,g)*360/g;
fj_csv(out,'records',d.jobs)
if d.phys
    fj_csv(out,'conditions',L,'slot first_s last_s samples meanWind_mps meanWave_m meanRPM meanPitch_deg meanPower_kW sdWind_mps sdWave_m sdRPM sdPitch_deg sdPower_kW maxMach maxBladeCoordinate maxEffectiveComponent_MPa')
    q=[j section F.key(section,:) h F.dim(section,[1 2 5])];
    fj_csv(out,'locations',q,'position section joint member side theta_deg D_m t_m thickness_gain')
else
    fj_csv(out,'conditions',L,'slot first_s last_s samples rank maxEffectiveComponent_MPa')
    q=[j F.key(section,:) h];
    fj_csv(out,'locations',q,'position section member side joint face bay thickness_mm thickness_gain theta_deg')
end
end
