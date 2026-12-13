function value = seal_mc_digest(varargin)
% SHA-256 over typed, length-delimited arrays (no random state, no temporary MAT).
md = java.security.MessageDigest.getInstance('SHA-256');
for k = 1:nargin
    a = varargin{k};
    if ischar(a), a = unicode2native(a,'UTF-8'); end
    header = [class(a) mat2str(size(a)) ':'];
    md.update(uint8(header));
    md.update(typecast(a(:),'uint8'));
end
value = lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
