%% Analysis & Plots for 3d tuning in MT
%% LAST UPDATE 02-04-2025 PSC 
% example - Kipp 20190412m - MUA session, this shoudld be the same as the
% poster example 


%% (1) aggregated RF

dvRf = dvRF2;
% xy grid for plotting fits 
spc = min([diff(dvRf.rf.xs); diff(dvRf.rf.ys)]);
[xxRF, yyRF] = meshgrid(dvRf.rf.xs(1)-10:.2:dvRf.rf.xs(end)+10, dvRf.rf.ys(1)-10:.2:dvRf.rf.ys(end)+10);
rfx = dvRf.rf.fit(:,3);rfy = dvRf.rf.fit(:,4);rfw = dvRf.rf.fit(:,5)*2.355; % fwhm from sd

% colormaps
cm = colorcet('R2', 'N',nunits); 
figSz = [10 10];H = figureFS([],'portrait',figSz);

% add stim location grid to last image
plot( dvRf.rf.xyz(:,1), dvRf.rf.xyz(:,2), 'o','color',.32*[1 1 1], 'markersize',3)
hold on, axis equal
set(gca, 'tag','rfAgg');colormap(cm);
lw = .5;fsz = 12;dotMin = 20; xlim([-10,30]);

% rf centers
hp = scatter(rfx, rfy,'.');hp.MarkerEdgeColor = "#80B3FF";
xyunity;box off

% RF circles
fitcut = .01;%prctile(dvRf.rf.r2, 10);
brtLvl = .7; % brighten ammount
hc = [];
stimX = mean(rfx); stimY = mean(rfy); % accStim center 

for u = 1:nunits
    if dvRf.rf.r2(u)<=fitcut
        ls_fit = '--';
    else
        ls_fit = '-';
    end
    
    if isfield(dvRf.rf, 'fxn')
        fout = dvRf.rf.fxn(dvRf.rf.fit(u,:), {xxRF(:),yyRF(:)});
        rf50 = dvRf.rf.fit(u,1) + dvRf.rf.fit(u,2)/2;
        % plot the countours 
       [~,hc(u)] = contour(xxRF, yyRF, reshape(fout, size(xxRF)), [1,1]*rf50, ...
           'color',"#80B3FF",'linestyle',ls_fit, 'linewidth',lw, 'xliminclude','off', 'yliminclude','off');
    end  
end
% accStim location 
scatter(stimX, stimY,70000,'lineWidth',1.5,'MarkerEdgeColor',"#0072BD");
scatter(stimX, stimY,100,'.','MarkerEdgeColor',"#0072BD");
uistack(hc, 'bottom'); % reorder the visual stacking order with handle hc
xlabel('Horizontal eccentricity (deg)'); ylabel('Vertical eccentricity (deg)');
sgtitle('MT Functional Mapping'); 

% ensemble average dir tuning inset 
axes('Position',[.7 .15 .1 .1]);box on;
polarplot(d2r([0;dirs2d([1:end])]), nanmean(dvT.tune.trMu(:,[end,1:end],:),[1,3]),'.-');hold on;

%% (2) 2D direction tuning & disparity tuning 
fid = fopen('/media/huklab/Extreme SSD/Penny_2d3dTuning/20220622/spk/KiloSort/leo_20220622bcde_M1P5_plxC/cluster_info.tsv');
C = textscan(fid, '%s%s%s%s%s%s%s%s%s%s%s');
dv=dvDD;
for u = 2:length(length(dv.uprb.sortId))
    ch(u-1) = str2num(C{6}{u})+1;
    sortId(u-1) = 1+(dv.uprb.sortId{(u-1),3});
end 
td = dv.pds.info.trodeDepth;
TD = td(ch);
trodeDepth = TD./1000;
%%
dv = dvDD;
nunits = size(dv.tune.trMu,3);
%trodeDepth = dv.pds.info.trodeDepth./1000;
dirs = dv.tune.dirs;
disps = dv.tune.disps;
dispTune=nan(length(disps),nunits);
dirTune = nan(length(dirs),nunits);
rspont = nan(nunits,1);
dispTI = nan(nunits,1);
dispbias = nan(nunits,1);

%% 
% a. Plot DIR TUNING for each disparity        (wrapping endpoint)
[spx, spy, figsz, spMargin, pbaxr, spbase] = mkProbeSubplots(nunits);
clear trTmpGauss; clear gaussparams;
for u = 1:nunits
    yl = [-0.1, 1.1] *round2(mmax(dv.tune.trMu(:,:,u)), 5);
    if yl(2)<50, yl(2)=50; end 
    xl = [-10,370]; xt = 0:90:360;
   
    trTmp = dv.tune.trMu(:,:,u);
    
    figure(1);
    sp = subplot_tight(spy, spx, u+spbase, spMargin); hold on;
    for D = 1:length(disps)
        [trTmpGauss(D,:),gaussparams(D,:)] = fitgaussian(dirs,trTmp(D,:));         
        ph = plot([0;dirs([1:end])], trTmp(D,[end,1:end]),'.',[0;dirs([1:end])],trTmpGauss(D,[end,1:end]), '-');
    end
    ylim(yl); xlim(xl);
    curveColor = get(ph, 'color');
    box off; set(sp, 'plotBoxAspectRatio', pbaxr, 'xtick',xt);
    sgtitle('DIRECTION TUNING for each disparity - Gaussian fit');

    % figure(2); 
    % sp2 = subplot_tight(spy, spx, u+spbase, spMargin); hold on;
    % for D = 1:length(disps)
    %     [trTmpGauss(D,:),gaussparams(D,:)] = fitgaussian(dirs,trTmp(D,:)); 
    %     mdl = fittype('gauss2');
    %     fittedmdl = fit(dirs,trTmp(D,:)',mdl);
    %     ph = plot(fittedmdl,dirs,trTmp(D,:));hold on; legend('hide');
    % end
    % ylim(yl);xlim(xl); 
    % curveColor = get(ph, 'color');
    % box off;set(sp2, 'plotBoxAspectRatio', pbaxr, 'xtick',xt);
    % sgtitle('DIRECTION TUNING for each disparity - Gauss2 fit');

    figure(3); 
    sp3 = subplot_tight(spy, spx, u+spbase, spMargin); hold on;
    for D = 1:length(disps)
        cher = trTmp(D,:);
        sampDirs = 45:10:360;
        smoTune = spline(dirs,cher,sampDirs);
        ph = plot([0;dirs([1:end])], trTmp(D,[end,1:end]),'.',[0,sampDirs],smoTune([end,1:end]), '-');hold on; legend('hide');
    end
    ylim(yl);xlim(xl); 
    curveColor = get(ph, 'color');
    box off;set(sp3, 'plotBoxAspectRatio', pbaxr, 'xtick',xt);
    sgtitle('DIRECTION TUNING for each disparity - spline fit');
end 

%% 
% b. Plot DISP TUNING for each direction        (wrapping endpoint)
[spx, spy, figsz, spMargin, pbaxr, spbase] = mkProbeSubplots(nunits);
clear trTmpGauss; clear gaussparams;

for u = 1:nunits
    yl = [-0.1, 1.1] *round2(mmax(dv.tune.trMu(:,:,u)), 5);
    if yl(2)<50, yl(2)=50; end 
    xl = 1.1*disps([1,end]); xt = -2:.5:2;
   
    trTmp = dv.tune.trMu(:,:,u);

    figure(4);
    sp = subplot_tight(spy, spx, u+spbase, spMargin); hold on;
    for D = 1:length(dirs)
        [trTmpGauss(:,D),gaussparams(:,D)] = fitgaussian(disps,trTmp(:,D));         
        ph = plot(disps, trTmp(:,D),'.',disps,trTmpGauss(:,D), '-');
    end
    ylim(yl); xlim(xl);
    curveColor = get(ph, 'color');
    box off; set(sp, 'plotBoxAspectRatio', pbaxr, 'xtick',xt);
    sgtitle('DISPARITY TUNING for each direction - Gaussian fit');

    % figure(5); 
    % sp2 = subplot_tight(spy, spx, u+spbase, spMargin); hold on;
    % for D = 1:length(dirs)
    %     mdl = fittype('gauss2');
    %     fittedmdl = fit(disps,trTmp(:,D),mdl);
    %     ph = plot(fittedmdl,disps,trTmp(:,D));hold on; legend('hide');
    % end
    % ylim(yl);xlim(xl); 
    % curveColor = get(ph, 'color');
    % box off;set(sp2, 'plotBoxAspectRatio', pbaxr, 'xtick',xt);
    % sgtitle('DISPARITY TUNING for each direction - Gauss2 fit');

    figure(6); 
    sp3 = subplot_tight(spy, spx, u+spbase, spMargin); hold on;
    for D = 1:length(dirs)
        cher = trTmp(:,D);
        sampDisps = -1.5:0.1:1.5;
        smoTune = spline(disps,cher,sampDisps);
        ph = plot(disps, trTmp(:,D),'.',sampDisps,smoTune, '-');hold on; legend('hide');
    end
    ylim(yl);xlim(xl); 
    curveColor = get(ph, 'color');
    box off;set(sp3, 'plotBoxAspectRatio', pbaxr, 'xtick',xt);
    sgtitle('DISPARITY TUNING for each direction - spline fit');
end 
%%
% c. Plot DIR-DISP Surface         (wrapping dir endpoint)
for u = 1:nunits 
    xl = [-10,370]; xt = 0:90:360;
    yl = 1.1*disps([1,end]); yt = -2:.5:2;
    [xx, yy] = meshgrid([0;dirs(:)], disps);
    trTmp = dv.tune.trMu(:,:,u);

    figure(7);
    sp = subplot_tight(spy, spx, u+spbase, spMargin);
    hold on;
    surf(xx, yy, trTmp(:,[end,1:end]), 'linestyle','none');
    box off; view(2);
    set(gca, 'plotBoxAspectRatio',pbaxr, 'xtick',xt, 'ytick',yt);
    xlim(xl);   xlabel('dir', 'fontsize',8); ylabel('disp', 'fontsize',8);
    ylim(yl); sgtitle('DIRECTION-DISPARITY Tuning Surface');
end 


%% 
% d. disparity selectivity 

for u = 1:nunits
 trTmp = dv.tune.trMu(:,:,u);
 dispTune(:,u) = mean(trTmp,2);

 cher = dispTune(:,u);
 sampDisps = -1.5:0.1:1.5;
 smoTune = spline(disps,cher,sampDisps);
 
 dispt = smoTune;
 dispIdx = find(dispt==max(dispt));
 dispbias(u) = sampDisps(dispIdx);
 
 rspont(u) = mean(trTmp,"all");
 rdispmax(u) = max(smoTune);
 rdispmin(u) = min(smoTune);
 dispTI(u) = (rdispmax(u)-rdispmin(u))./(rdispmax(u)-rspont(u));

 % dispt = dispTune(:,u);
 % dispIdx = find(dispt==max(dispt));
 % dispbias(u) = dvDDm.tune.disps(dispIdx);
 % dirTune(:,u) = (mean(trTmp,1))';
 % rspont(u) = mean(trTmp,"all");
 % rdispmax(u) = max(dispTune(:,u));
 % rdispmin(u) = min(dispTune(:,u));
 % dispTI(u) = (rdispmax(u)-rdispmin(u))./(rdispmax(u)-rspont(u));

end 

% plot it 
figure();
for u = 1:nunits

    plot(trodeDepth(u),dispbias(u),'-o','MarkerSize',(dispTI(u)*1.5),'MarkerEdgeColor','black','MarkerFaceColor','black'); hold on;

end
plot(trodeDepth,dispbias,'-k','LineWidth',1);hold on;
sgtitle('Disparity selectivity');

%% (3) 3D direction vector tuning 
dv = dvXZ;
viewdist = dv.pds.baseParams.display.viewdist;
%trodeDepth = dv.pds.info.trodeDepth./1000;
%nunits = size(dv.tune.trMu,3);
nunits = size(dvXZ.tune.trMu,2);
dirs = dv.tune.dirs;
dirs3d = dirs(dirs(:,2)==90, 1);
dirs2d = dirs(dirs(:,2)==0,1);
nunits
%%
% a. 
[spx, spy, figsz, spMargin, pbaxr, spbase] = mkProbeSubplots(nunits);
for u = 1:nunits
    if ndims(dv.tune.trMu)==3
        trTmp2 = dv.tune.trMu(:, 1, u);
        trTmp3 = dv.tune.trMu(:, 2, u);
    else
        trTmp2 = dv.tune.trMu(dirs(:,2)==0, u);
        trTmp3 = dv.tune.trMu(dirs(:,2)==90, u);
    end

    yl = [-0.1, 1.1] *round2(mmax([trTmp2(:);trTmp3(:)]), 5);
    xl = [-10,370]; xt = 0:10:360;


%     % Plot 2D (fronto/XY), wrapping endpoint 
%     if ~isempty(dirs2d)
%         figure(777)
%         sp = subplot_tight(spy, spx, u+spbase, spMargin); hold on;
%         mdl = fittype('gauss2');
%         fittedmdl = fit(dirs2d,trTmp2,mdl);
%         %ph = plot((dirs2d([end,1:end])), trTmp2([end,1:end]),'.');
%         ph =plot((dirs2d([1:end])), trTmp2([1:end]),'--');
%         plh = plot(fittedmdl,dirs2d,trTmp2);hold on; legend('hide');
%         %ylim(yl);
%         xlim(xl);
%         curveColor = get(plh, 'color');box off;
%         sgtitle('2D DIRECTION TUNING - Gauss2 fit');
%     
%     end

    % Plot XZ tuning, wrapping endpoint 
    if ~isempty(dirs3d)
        figure(888);
        sp1 = subplot_tight(spy, spx, u+spbase, spMargin); hold on;

        mdl = fittype('gauss2');
        fittedmdl = fit(dirs3d,trTmp3,mdl);
        ph3 =plot((dirs3d([1:end])), trTmp3([1:end]),'--');
        plh3 = plot(fittedmdl,dirs3d,trTmp3);hold on; legend('hide');
        %ylim(yl);
        xlim(xl);
        curveColor = get(plh3, 'color');box off;
        sgtitle('3D DIRECTION TUNING - Gauss2 fit');

    end    

end 

%% (4) 3D selectivity: decomposition of 3D components along the penetration 
dv = dvXZ;
viewdist = dv.pds.baseParams.display.viewdist;
%trodeDepth = dv.pds.info.trodeDepth./1000;
%nunits = size(dv.tune.trMu,3);
nunits = size(dv.tune.trMu,2);
rx = nan(nunits,1);
ry = nan(nunits,1);
rz = nan(nunits,1);

dirs = dv.tune.dirs;
dirs3d = dirs(dirs(:,2)==90, 1);
dirs2d = dirs(dirs(:,2)==0,1);

dp2 = dv.tune.dir2d(2,:);
dp3 = dv.tune.dir3d(2,:);

cosXY = cos(deg2rad(dirs2d));
sinXY = sin(deg2rad(dirs2d));
sinXZ = sin(deg2rad(dirs3d));

mcosXY = norm(cosXY,"fro");
msinXY = norm(sinXY,"fro");
msinXZ = norm(sinXZ,"fro");

for  u = 1:nunits

    if ndims(dv.tune.trMu)==3
        trTmp2 = squeeze(dv.tune.trMu(:, 1, u));
        trTmp3 = squeeze(dv.tune.trMu(:, 2, u));
    else
        trTmp2 = squeeze(dv.tune.trMu(dirs(:,2)==0, u));
        trTmp3 = squeeze(dv.tune.trMu(dirs(:,2)==90, u));
    end
    % trTmp2 = squeeze(dvXZ.tune.trMu(:, 1, u));
    % trTmp3 = squeeze(dvXZ.tune.trMu(:, 2, u));

    rx(u) = (transpose(trTmp2)*cosXY)./(norm(trTmp2,"fro")*mcosXY);
    ry(u) = (transpose(trTmp2)*sinXY)./(norm(trTmp2,"fro")*msinXY);
    rz(u) = (transpose(trTmp3)*sinXZ)./(norm(trTmp3,"fro")*msinXZ);

end
%%
figure(); subplot(411)
for u = 1:nunits
    plot(trodeDepth(u),rx(u),'-o','MarkerSize',dp2(u)*15,'MarkerEdgeColor','blue','MarkerFaceColor','blue');hold on;
end 
plot(trodeDepth,rx,'-b','LineWidth',1);hold on; 
ylim([-0.6,0.6]); title('Horizontal (x)')

subplot(412);
for u = 1:nunits    
    plot(trodeDepth(u),ry(u),'-o','MarkerSize',dp2(u)*15,'MarkerEdgeColor','green','MarkerFaceColor','green');hold on;
end 
plot(trodeDepth,ry,'-g','LineWidth',1);hold on;
ylim([-0.6,0.6]);title('Vertical (y)');ylabel('decomposition value/selectivity')

subplot(413);
for u = 1:nunits
    plot(trodeDepth(u),rz(u),'-o','MarkerSize',dp3(u)*15,'MarkerEdgeColor','red','MarkerFaceColor','red');hold on;
end 
plot(trodeDepth,rz,'-r','LineWidth',1);hold on;
ylim([-0.4,0.4]); title('Depth (z)');xlabel('recording depth (mm)');

subplot(414);
for u = 1:nunits
    plot(trodeDepth(u),dispbias(u),'-o','MarkerSize',dispTI(u)*1.5,'MarkerEdgeColor','black','MarkerFaceColor','black'); hold on;
end
plot(trodeDepth,dispbias,'-k','LineWidth',1);hold on;
title('Disparity selectivity - spline fit');

sgtitle("Decomposition of X, Y, Z response & Disparity selectivity")


%%
% all recording sections in a session (if not recorded @ only one depth)

figure(); subplot(411)
for u = 1:nunits
    plot(trodeDepthAll(u,1),rxAll(u,1),'-o','MarkerSize',dp2All(1,u)*15,'MarkerEdgeColor','blue','MarkerFaceColor','blue');hold on;
    plot(trodeDepthAll(u,2),rxAll(u,2),'-square','MarkerSize',dp2All(2,u)*15,'MarkerEdgeColor','blue','MarkerFaceColor','blue');hold on;
    %plot(trodeDepthAll(u,3),rxAll(u,3),'-^','MarkerSize',dp2All(3,u)*15,'MarkerEdgeColor','blue','MarkerFaceColor','blue');hold on;
    %plot(trodeDepthAll(u,4),rxAll(u,4),'-pentagram','MarkerSize',dp2All(4,u)*15,'MarkerEdgeColor','blue','MarkerFaceColor','blue');hold on;
     
end 
plot(trodeDepthAll(:,1),rxAll(:,1),'-b','LineWidth',1);hold on; 
plot(trodeDepthAll(:,2),rxAll(:,2),'-b','LineWidth',1);hold on; 
%plot(trodeDepthAll(:,3),rxAll(:,3),'-b','LineWidth',1);hold on; 
%plot(trodeDepthAll(:,4),rxAll(:,4),'-b','LineWidth',1);hold on; 
ylim([-0.6,0.6]); title('Horizontal (x)')

subplot(412);
for u = 1:nunits   
    plot(trodeDepthAll(u,1),ryAll(u,1),'-o','MarkerSize',dp2All(1,u)*15,'MarkerEdgeColor','green','MarkerFaceColor','green');hold on;
    plot(trodeDepthAll(u,2),ryAll(u,2),'-square','MarkerSize',dp2All(2,u)*15,'MarkerEdgeColor','green','MarkerFaceColor','green');hold on;
    %plot(trodeDepthAll(u,3),ryAll(u,3),'-^','MarkerSize',dp2All(3,u)*15,'MarkerEdgeColor','green','MarkerFaceColor','green');hold on;
    %plot(trodeDepthAll(u,4),ryAll(u,4),'-pentagram','MarkerSize',dp2All(4,u)*15,'MarkerEdgeColor','green','MarkerFaceColor','green');hold on;
end 
plot(trodeDepthAll(:,1),ryAll(:,1),'-g','LineWidth',1);hold on;
plot(trodeDepthAll(:,2),ryAll(:,2),'-g','LineWidth',1);hold on;
%plot(trodeDepthAll(:,3),ryAll(:,3),'-g','LineWidth',1);hold on;
%plot(trodeDepthAll(:,4),ryAll(:,4),'-g','LineWidth',1);hold on;
ylim([-0.6,0.6]);title('Vertical (y)');ylabel('decomposition value/selectivity')

subplot(413);
for u = 1:nunits
    plot(trodeDepthAll(u,1),rzAll(u,1),'-o','MarkerSize',dp3All(1,u)*15,'MarkerEdgeColor','red','MarkerFaceColor','red');hold on;
    plot(trodeDepthAll(u,2),rzAll(u,2),'-square','MarkerSize',dp3All(2,u)*15,'MarkerEdgeColor','red','MarkerFaceColor','red');hold on;
    %plot(trodeDepthAll(u,3),rzAll(u,3),'-^','MarkerSize',dp3All(3,u)*15,'MarkerEdgeColor','red','MarkerFaceColor','red');hold on;
    %plot(trodeDepthAll(u,4),rzAll(u,4),'-pentagram','MarkerSize',dp3All(4,u)*15,'MarkerEdgeColor','red','MarkerFaceColor','red');hold on;
end 
plot(trodeDepthAll(:,1),rzAll(:,1),'-r','LineWidth',1);hold on;
plot(trodeDepthAll(:,2),rzAll(:,2),'-r','LineWidth',1);hold on;
%plot(trodeDepthAll(:,3),rzAll(:,3),'-r','LineWidth',1);hold on;
%plot(trodeDepthAll(:,4),rzAll(:,4),'-r','LineWidth',1);hold on;
ylim([-0.6,0.6]); title('Depth (z)');xlabel('recording depth (mm)');

subplot(414);
for u = 1:nunits
    plot(trodeDepthAll(u,1),dispbiasAll(u,1),'-o','MarkerSize',dispTIAll(u,1)*1.5,'MarkerEdgeColor','black','MarkerFaceColor','black'); hold on;
    plot(trodeDepthAll(u,2),dispbiasAll(u,2),'-square','MarkerSize',dispTIAll(u,2)*1.5,'MarkerEdgeColor','black','MarkerFaceColor','black'); hold on;
    %plot(trodeDepthAll(u,3),dispbiasAll(u,3),'-^','MarkerSize',dispTIAll(u,3)*1.5,'MarkerEdgeColor','black','MarkerFaceColor','black'); hold on;
    %plot(trodeDepthAll(u,4),dispbiasAll(u,4),'-pentagram','MarkerSize',dispTIAll(u,4)*1.5,'MarkerEdgeColor','black','MarkerFaceColor','black'); hold on;
end
plot(trodeDepthAll(:,1),dispbiasAll(:,1),'-k','LineWidth',1);hold on;
plot(trodeDepthAll(:,2),dispbiasAll(:,2),'-k','LineWidth',1);hold on;
%plot(trodeDepthAll(:,3),dispbiasAll(:,3),'-k','LineWidth',1);hold on;
%plot(trodeDepthAll(:,4),dispbiasAll(:,4),'-k','LineWidth',1);hold on;
title('Disparity selectivity - spline fit');

sgtitle("Decomposition of X, Y, Z response & Disparity selectivity")


%% (**) save data back to the dv structure 
analysis.trodeDepthAll = trodeDepthAll;
analysis.rxAll = rxAll;
analysis.ryAll = ryAll;
analysis.rzAll = rzAll;
analysis.dp2All = dp2All;
analysis.dp3All = dp3All;
analysis.dispbiasAll = dispbiasAll;
analysis.dispTIAll = dispTIAll;
%%
analysis.trodeDepthAll = trodeDepth;
analysis.rxAll = rx;
analysis.ryAll = ry;
analysis.rzAll = rz;
analysis.dp2All = dp2;
analysis.dp3All = dp3;
analysis.dispbiasAll = dispbias;
analysis.dispTIAll = dispTI;

%%
save('dv20220622_A','analysis','dvDD','dvXZ','-v7.3');

%%

dv.tune.ori2d(:,u) = [op2, ob2];
dv.tune.dir2d(:,u) = [dp2, db2];
dv.tune.ori3d(:,u) = [op3, ob3];
dv.tune.dir3d(:,u) = [dp3, db3];


