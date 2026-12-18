function hex=fj_hash(p,kind)
md=java.security.MessageDigest.getInstance('SHA-256');
if nargin>1 && kind=="text"
    md.update(typecast(unicode2native(char(p),'UTF-8'),'int8'));
else
    f=fopen(p,'rb');assert(f>0,'Missing input %s',p)
    exit=onCleanup(@()fclose(f));
    while true
        b=fread(f,2^21,'*int8');
        if isempty(b),break,end
        md.update(b);
    end
end
hex=lower(string(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[])));
end
