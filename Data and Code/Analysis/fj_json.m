function fj_json(p,obj)
d=fileparts(p);if ~isfolder(d),mkdir(d);end
f=fopen(p,'wt','n','UTF-8');assert(f>0);cl=onCleanup(@()fclose(f));
fprintf(f,'%s\n',jsonencode(obj,'PrettyPrint',true,'ConvertInfAndNaN',true));
end
