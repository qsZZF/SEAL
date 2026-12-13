function [source,meta]=seal_tfmxne_bcd(data,gain,space,temporal,ratio,percent,opts,stout)
% Adapted from MNE-Python1.6.0 mxne_optim.py (BSD-3-Clause).
% Upstream authors: Alexandre Gramfort, Daniel Strohmeier, Mathurin Massias.
% Copyright © 2011-2022, authors of MNE-Python
% All rights reserved.
% 
% Redistribution and use in source and binary forms, with or without
% modification, are permitted provided that the following conditions are met:
%     * Redistributions of source code must retain the above copyright
%       notice, this list of conditions and the following disclaimer.
%     * Redistributions in binary form must reproduce the above copyright
%       notice, this list of conditions and the following disclaimer in the
%       documentation and/or other materials provided with the distribution.
%     * Neither the name of the copyright holder nor the names of its
%       contributors may be used to endorse or promote products derived from
%       this software without specific prior written permission.
% 
% THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
% ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
% WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
% DISCLAIMED. IN NO EVENT SHALL COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY
% DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
% (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
% LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
% ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
% (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
% SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
% MNE1.6 BCD structure; finite active-set cap and valid empty-set handling.
% Interior frequencies occur twice in one-sided norms and synthesis adjoint.
if nargin < 8, stout = false; end
[~,times]=size(data);sources=size(gain,2);nd=double(opts.NumOrientations);positions=sources/nd;
windowSize=double(opts.WindowSize);step=double(opts.TimeStep);
if stout && times*ceil(times/step)*(windowSize/2+1)>2e6
    [phi,synthesis,frequencyWeight]=frameOperators(times,windowSize,step);
else
    [op,frequencyWeight]=analysisOperator(times,windowSize,step);
    phi=@(x)x*op;synthesis=@(z)real((z.*frequencyWeight)*op');
end
energy=sum(data(:).^2);threshold=opts.Tolerance*energy;
maximum=dualNorm(gain,data,phi,frequencyWeight,ratio,nd,stout);
if percent
    scale=.01*maximum;
else
    projected=gain'*data;
    if nd==1,scale=.01*max(abs(projected(:)));
    else,scale=.01*max(sqrt(sum(reshape(sum(projected.^2,2),nd,[]),1)));end
end
meta=struct('ActiveSet',false(1,sources),'Lipschitz',0,'FinalError',0, ...
    'Converged',true,'StopReason','ZeroDataOrGain','NumIterations',0,'ActiveSetIterations',0, ...
    'DualityGap',0,'RelativeDualGap',0,'StoppingCriterion','relative_primal_dual_gap','ObjectiveHistory',[],'GapHistory',[],'ScalingFactor',scale, ...
    'EffectiveMneAlpha',0,'EffectiveL1Ratio',ratio,'AlphaSpace',space,'AlphaTime',temporal);
source=zeros(sources,times);
if energy==0||scale==0,return;end
meta.EffectiveMneAlpha=100*(space+temporal)*scale/maximum;
gain=gain/scale;curvature=zeros(1,positions);
for j=1:positions
    ix=(j-1)*nd+(1:nd);block=gain(:,ix);curvature(j)=norm(block'*block,2);
end
if ~isempty(opts.Lipschitz)
    validateattributes(opts.Lipschitz,{'numeric'},{'real','finite','scalar','positive'});
    if opts.Lipschitz<max(curvature)*(1-1e-12)
        error('seal_TFMxNE:InvalidLipschitz','Lipschitz must bound every block curvature.');
    end
    curvature(:)=opts.Lipschitz;
end
meta.Lipschitz=max(curvature);meta.BlockLipschitz=curvature;
z=cell(1,positions);active=false(1,positions);residual=data;
bestDual=-Inf;objective=[];gaps=[];passes=0;gap=Inf;converged=false;
if space+temporal==0
    source=pinv(gain)*data/scale;meta.ActiveSet=any(source~=0,2)';
    meta.StopReason='UnregularizedLeastSquares';return;
end
if maximum/scale <= (space+temporal)*(1+1e-14)
    meta.StopReason='EmptyOptimalSolution';meta.ObjectiveHistory=.5*energy;return;
end
for outer=1:opts.MaxIterations
    previousActive=active;previousZ=z;
    sweep(1:positions);passes=passes+1;
    restricted=find(active);initialCount=numel(restricted);restrictedBest=-Inf;
    for inner=1:opts.MaxIterations
        sweep(restricted);passes=passes+1;
        if mod(inner,10)==0
            [innerGap,primal,restrictedBest]=certificate(restricted,restrictedBest);
            objective(end+1)=primal;gaps(end+1)=innerGap; %#ok<AGROW>
            if innerGap<threshold,break;end
        end
        if nnz(active(restricted))<=.5*initialCount,break;end
    end
    [gap,primal,bestDual]=certificate(1:positions,bestDual);
    objective(end+1)=primal;gaps(end+1)=gap; %#ok<AGROW>
    if gap<threshold||gap<=10*eps(max(primal,energy)),converged=true;break;end
end
for j=find(active)
    ix=(j-1)*nd+(1:nd);source(ix,:)=synthesis(z{j})/scale;
end
meta.ActiveSet=repelem(active,nd);meta.RelativeDualGap=gap/energy;
meta.FinalError=Inf;
if isequal(active,previousActive)
    currentCoefficients=vertcat(z{active});previousCoefficients=vertcat(previousZ{active});
    meta.FinalError=norm(abs(currentCoefficients-previousCoefficients),2)/(norm(abs(previousCoefficients),2)+eps);
end
meta.Converged=converged;meta.StopReason='MaxIterations';
if converged,meta.StopReason='DualityGap';end
meta.NumIterations=passes;meta.ActiveSetIterations=outer;
meta.DualityGap=gap;meta.ObjectiveHistory=objective;meta.GapHistory=gaps;

    function sweep(candidates)
        for jj=candidates
            lc=curvature(jj);if lc==0,continue;end
            ix=(jj-1)*nd+(1:nd);block=gain(:,ix);
            gradient=block'*residual/lc;candidate=gradient;wasActive=active(jj);
            if wasActive
                previous=synthesis(z{jj});residual=residual+block*previous;candidate=candidate+previous;
            end
            active(jj)=false;
            % A stored coefficient can have energy outside the analysis range.
            if (~stout || ~wasActive) && norm(candidate,'fro')<=space/lc
                z{jj}=[];continue
            end
            proposal=phi(gradient);if wasActive,proposal=proposal+z{jj};end
            columnNorm=sqrt(sum(abs(proposal).^2,1));
            proposal=proposal.*max(1-(temporal/lc)./max(columnNorm,realmin),0);
            groupNorm=sqrt(sum(sum(abs(proposal).^2,1).*frequencyWeight));
            if groupNorm<=space/lc,z{jj}=[];continue;end
            proposal=proposal*(1-space/lc/groupNorm);z{jj}=proposal;active(jj)=true;
            residual=residual-block*synthesis(proposal);
        end
    end
    function [gapValue,primal,best]=certificate(candidates,best)
        spatialPenalty=0;timePenalty=0;fitted=zeros(size(data));
        for jj=find(active)
            ix=(jj-1)*nd+(1:nd);fitted=fitted+gain(:,ix)*synthesis(z{jj});
            norms=sum(abs(z{jj}).^2,1);
            spatialPenalty=spatialPenalty+sqrt(sum(norms.*frequencyWeight));
            timePenalty=timePenalty+sum(sqrt(norms).*frequencyWeight);
        end
        residual=data-fitted;residualEnergy=sum(residual(:).^2);
        primal=.5*residualEnergy+space*spatialPenalty+temporal*timePenalty;
        columns=reshape((candidates-1)*nd+(1:nd)',1,[]);
        dual=dualNorm(gain(:,columns),residual,phi,frequencyWeight,ratio,nd,stout);
        factor=min(1,(space+temporal)/max(dual,realmin));
        best=max(best,(factor-.5*factor^2)*residualEnergy+factor*sum(sum(residual.*fitted)));
        gapValue=max(0,primal-best);
    end
end

function value=dualNorm(gain,residual,phi,weights,ratio,nd,stout)
if isempty(gain),value=0;return;end
if stout && (size(gain,2)>size(gain,1) || size(gain,2)*numel(weights)>2e6)
    % Analysis acts along time, so it commutes with sensor-to-source projection.
    sensorCoefficients=phi(residual);
    groupsPerBatch=max(1,floor(5e5/(nd*numel(weights))));
    positions=size(gain,2)/nd;
    value=0;
    for start=1:groupsPerBatch:positions
        last=min(start+groupsPerBatch-1,positions);
        columns=(start-1)*nd+1:last*nd;
        coefficients=gain(:,columns)'*sensorCoefficients;
        value=max(value,coefficientDualNorm(coefficients,weights,ratio,nd));
    end
else
    value=coefficientDualNorm(phi(gain'*residual),weights,ratio,nd);
end
end

function value=coefficientDualNorm(coefficients,weights,ratio,nd)
groups=sqrt(reshape(sum(reshape(abs(coefficients).^2,nd,[]),1),size(coefficients,1)/nd,[]));
value=0;
for j=1:size(groups,1)
    y=groups(j,:);largest=max(y);
    if ratio==0,candidate=sqrt(sum(y.^2.*weights));
    elseif ratio==1,candidate=largest;
    elseif largest==0,candidate=0;
    else
        keep=y>ratio*largest;
        if nnz(keep)==1
            % Unlike MNE1.6's shortcut, retain negative-frequency multiplicity.
            % Solve w*(y-r*nu)^2=(1-r)^2*nu^2 for this single retained bin.
            multiplicity=sqrt(weights(keep));
            candidate=largest*multiplicity/(1-ratio+ratio*multiplicity);
        else
            ys=y(keep);w=weights(keep);[ys,order]=sort(ys,'descend');w=w(order);
            ys=repelem(ys,w);s2=cumsum(ys.^2);s1=cumsum(ys);count=1:numel(ys);
            upper=s2./ys.^2-2*s1./ys+count;
            index=find(upper>(1-ratio)^2/ratio^2,1)-1;
            if isempty(index),index=numel(ys);end
            index=max(index,1);denominator=ratio^2*count(index)-(1-ratio)^2;
            if abs(denominator)<1e-10,candidate=s2(index)/(2*ratio*s1(index));
            else
                delta=(ratio*s1(index))^2-s2(index)*denominator;
                candidate=(ratio*s1(index)-sqrt(max(delta,0)))/denominator;
            end
        end
    end
    value=max(value,candidate);
end
end

function [operator,weights]=analysisOperator(times,windowSize,step)
windowSize=double(windowSize);step=double(step);
steps=ceil(times/step);frequencies=windowSize/2+1;
window=sin((.5:windowSize-.5)/windowSize*pi);
overlap=zeros(1,(steps-1)*step+windowSize);
for k=1:steps
    ix=(k-1)*step+(1:windowSize);overlap(ix)=overlap(ix)+window.^2;
end
normalizer=sqrt(windowSize*overlap);padded=zeros(times,numel(overlap));start=(windowSize-step)/2;
padded(:,start+(1:times))=eye(times);operator=complex(zeros(times,steps*frequencies));
for k=1:steps
    ix=(k-1)*step+(1:windowSize);transformed=fft(padded(:,ix).*(window./normalizer(ix)),[],2);
    operator(:,k:steps:end)=transformed(:,1:frequencies);
end
weights=2*ones(1,steps*frequencies);weights(1:steps)=1;weights(end-steps+1:end)=1;
end

function [analysis,synthesis,weights]=frameOperators(times,windowSize,step)
% Matrix-free form of the same Parseval frame used by analysisOperator.
steps=ceil(times/step);
frequencies=windowSize/2+1;
indices=(1:windowSize)'+step*(0:steps-1);
extent=indices(end);
window=sin((.5:windowSize-.5)'*pi/windowSize);
overlap=accumarray(indices(:),repmat(window.^2,steps,1),[extent 1]);
tapers=window./sqrt(windowSize*overlap(indices));
samples=(windowSize-step)/2+(1:times);
weights=2*ones(1,steps*frequencies);
weights(1:steps)=1;
weights(end-steps+1:end)=1;
analysis=@analyze;
synthesis=@synthesize;

    function coefficients=analyze(values)
        padded=zeros(size(values,1),extent);
        padded(:,samples)=values;
        coefficients=complex(zeros(size(values,1),steps*frequencies));
        for k=1:steps
            bins=fft(padded(:,indices(:,k)).*tapers(:,k)',[],2);
            coefficients(:,k:steps:end)=bins(:,1:frequencies);
        end
    end

    function values=synthesize(coefficients)
        padded=zeros(size(coefficients,1),extent);
        for k=1:steps
            positive=coefficients(:,k:steps:end);
            both=[positive conj(positive(:,frequencies-1:-1:2))];
            frame=windowSize*real(ifft(both,[],2)).*tapers(:,k)';
            idx=indices(:,k);
            padded(:,idx)=padded(:,idx)+frame;
        end
        values=padded(:,samples);
    end
end
