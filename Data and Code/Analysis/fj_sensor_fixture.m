function fj_sensor_fixture(d)
if ~isfolder(d),mkdir(d);end
T=table((1:3)',repmat(120000,3,1),[NaN;1;550.125],["demo_A";"demo_A";"demo_B"],...
    'VariableNames',{'block','length','gap_to_prior_s','chunk'});
t=(0:119999)'/200;
for j=1:3
    name="example"+j+".bin";file=fullfile(d,name);
    z=[t,cos((j+2)*t)+.3*sin(t*13),cos((j+.4)*t)+sin(t*6)/j];
    f=fopen(file,'wb','ieee-le');assert(f>0);fwrite(f,z','single');fclose(f);
    T.path(j,1)=name;T.sha256(j,1)=fj_hash(file);T.pair_hash(j,1)=fj_hash(string(j)+"_test","text");
end
fj_csv(d,'blocks',T)
fj_json(fullfile(d,'manifest.json'),struct('synthetic',true,'records',3,'groups',2));
end
