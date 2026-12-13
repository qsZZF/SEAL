function [L, cortex, time] = seal_mc_load_forward_model(cfg)
%SEAL_MC_LOAD_FORWARD_MODEL Read a compact SEAL benchmark or a Brainstorm pair.
if cfg.algorithmOptions.NumOrientations ~= 1
    error('seal_mc:Orientation','This Monte Carlo benchmark expects fixed orientations.');
end
gain = load(cfg.paths.gainFile);
if strcmp(cfg.paths.gainFile,cfg.paths.cortexFile)
    mesh = gain;
else
    mesh = load(cfg.paths.cortexFile);
end
if isfield(mesh,'vertices_m')
    cortex = struct('Vertices',mesh.vertices_m,'Faces',mesh.faces);
else
    cortex = variable(mesh,{'Cortex_default','Cortex','cortex'});
end
xyz = double(cortex.Vertices);
faces = double(cortex.Faces);
n = size(xyz,1);
validateattributes(xyz,{'double'},{'finite','real','size',[n 3],'nonempty'});
validateattributes(faces,{'double'},{'integer','positive','ncols',3,'<=',n,'nonempty'});
lead = variable(gain,{'L','Gain_default','LeadField','Gain','leadfield'});
if isstruct(lead)
    L = double(lead.Gain);
    if size(L,2) == 3*n && isfield(lead,'GridOrient')
        % One XYZ triplet per source. Project onto the supplied surface normal.
        orient = double(lead.GridOrient);
        validateattributes(orient,{'double'},{'finite','real','size',[n 3]});
        L = L*sparse(1:3*n,repelem(1:n,3),reshape(orient',[],1),3*n,n);
    end
else
    L = double(lead);
end
validateattributes(L,{'double'},{'finite','real','2d','nonempty','ncols',n});
if cfg.simulation.averageReference
    L = (eye(size(L,1))-1/size(L,1))*L;
end
if ~any(L(:)), error('seal_mc:ZeroGain','No observable lead field.'); end
cortex.Vertices = xyz;
cortex.Faces = faces;
if ~isfield(cortex,'VertConn') || isempty(cortex.VertConn)
    edges = sparse(faces(:),reshape(faces(:,[2 3 1]),[],1),1,n,n);
    cortex.VertConn = spones(edges+edges');
end
assert(isequal(size(cortex.VertConn),[n n]),'Invalid vertex connectivity.');
% DataGeneration uses the same m/mm convention.
scale = 1;
if max(abs(xyz(:))) < 10, scale = 1000; end
cortex.CoordinateScaleToMm = scale;
ab = xyz(faces(:,2),:)-xyz(faces(:,1),:);
ac = xyz(faces(:,3),:)-xyz(faces(:,1),:);
third = vecnorm(cross(ab,ac,2),2,2)*(scale^2/6);
cortex.VertexArea = accumarray(faces(:),repmat(third,3,1),[n 1]);
assert(all(cortex.VertexArea>0),'Every source must have positive area.');
s = cfg.simulation;
validateattributes(s.samplingRate,{'numeric'},{'scalar','positive','finite'});
time = s.timeWindow(1):1/s.samplingRate:s.timeWindow(2);
assert(numel(time)>1,'Time window must contain at least two samples.');
end

function value = variable(data,names)
fields = fieldnames(data);
key = intersect(names,fields,'stable');
if isempty(key) && isscalar(fields), key = fields; end
if isempty(key), error('seal_mc:Model','No recognized model variable in MAT file.'); end
value = data.(key{1});
end
