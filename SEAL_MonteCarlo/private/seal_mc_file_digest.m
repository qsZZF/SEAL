function value = seal_mc_file_digest(files,portable)
% Record the contents, not the location, of one or more dependencies.
if nargin<2, portable=false; end
md = java.security.MessageDigest.getInstance('SHA-256');
for k=1:numel(files)
    file = files{k};
    fid = fopen(file,'rb');
    if fid<0, error('seal_mc:MissingFile','Cannot read %s',file); end
    guard = onCleanup(@() fclose(fid));
    bytes = fread(fid,Inf,'*uint8');
    if endsWith(file,'.m')
        bytes(bytes==13) = [];
        if portable
            % Ignore trailing blanks and newline conventions on checkout.
            code = regexprep(char(bytes.'),'[ \t]+(?=\n|$)','');
            bytes = uint8(regexprep(code,'\n+$','')).';
        end
    end
    md.update(typecast(uint64(numel(bytes)),'uint8'));
    md.update(bytes);
    clear guard
end
value = lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
