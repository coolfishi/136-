clear all 
close all
clc
tic
% add function
% addpath([pwd,'/CCMWOA']);
%  addpath([pwd,'/Origin']);
%  addpath([pwd,'/statics']);
%  addpath([pwd,'/subFunction']);
%  addpath([pwd,'/cec05']);
addpath(genpath(pwd));
%%parm setting
% option setting
SearchAgents_no=30; % Number of search agents
NumofRecord=40;
dim=30;
% MaxFEs=dim*5000*2;
MaxFEs=dim*10000;
%% basic algoritem
% algorithmName={'CCMWOA','WOA','BA','FA','MFO'};
%% advanced algorithm
% algorithmName={'CCMWOA','DECLS','CGPSO','ALCPSO','BLPSO'};
%% algorithm
% algorithmName={'CCMWOA10','CCMWOA100','CCMWOA500','CCMWOA1000','CCMWOA1500','CCMWOA2000','CCMWOA2500'};
% algorithmName={'BeginchaosCLSSCA_MaxFEs','BeginchaosMSCA_MaxFEs','CLSMSCA_MaxFEs','GausMSCA_MaxFEs','GBMSCA_MaxFEs','OBL2MSCA_MaxFEs','COVMSCA_MaxFEs','GausCLSSCA_MaxFEs','GBSCA_MaxFEs','COVSCA_MaxFEs','CLSSCA_MaxFEs2','SCA_MaxFEs'};
%,'MGSCA_V_MaxFEs','MSCA_MaxFEs','OGSCA_V_Limit_MaxFEs','OMSCA_Limit_MaxFEs','OSCA_Limit_MaxFEs','SCA_MaxFEs'
% algorithmName={'GausSCA_MaxFEs','COVSCA_MaxFEs','CLSSCA_MaxFEs2','BeginchaosSCA_MaxFEs','GBSCA_MaxFEs','OBL2SCA_MaxFEs'};
% algorithmName={'CLSSCA_MaxFEs','CLSSCA_MaxFEs2'};
% algorithmName={'GBSCA_MaxFEs','COVSCA_MaxFEs','CLSSCA_MaxFEs2','DECLS','CGPSO','ALCPSO','BLPSO'};
% algorithmName={'GBSCA_MaxFEs','COVSCA_MaxFEs','CLSSCA_MaxFEs2','DECLS','CGPSO','ALCPSO','BLPSO'};
% algorithmName={'OMGSCA_V_Limit_MaxFEs','OMGSCA_V_Limit_MaxFEs_NoQN','OBL2COVMSCA_MaxFEs','BeginchaosCLSMSCA_MaxFEs','GausCLSMSCA_MaxFEs','BeginchaosCLSSCA_MaxFEs','BeginchaosMSCA_MaxFEs','CLSMSCA_MaxFEs','GausMSCA_MaxFEs','GBMSCA_MaxFEs','OBL2MSCA_MaxFEs','COVMSCA_MaxFEs','GausCLSSCA_MaxFEs','GBSCA_MaxFEs','COVSCA_MaxFEs','CLSSCA_MaxFEs2','SCA_MaxFEs'};
% algorithmName={'GBSCA_MaxFEs','COVSCA_MaxFEs','CLSSCA_MaxFEs2','GausSCA_MaxFEs','BeginchaosSCA_MaxFEs','OBL2SCA_MaxFEs','SCA_MaxFEs'};
% 'GBSCA_MaxFEs','MSCA_MaxFEs','COVSCA_MaxFEs','OSCA_Limit_MaxFEs','BeginchaosSCA_MaxFEs','OBL2SCA_MaxFEs','LevySCA_MaxFEs','GausSCA_MaxFEs','CLSSCA_MaxFEs2','SCA_MaxFEs'};
% ASCA_PSO','CGSCA','Hybrid_SCA_PSO','MSCA2','OBSCA','SCADE
% algorithmName={'BeginchaosMGSCA_V_MaxFEs','CLSMGSCA_V_MaxFEs','COVMGSCA_V_MaxFEs','GausMGSCA_V_MaxFEs','GBMGSCA_V_MaxFEs','LevyMGSCA_V_MaxFEs','OBL2MGSCA_V_MaxFEs'};
% algorithmName={'BeginchaosSCA_MaxFEs_ChangePos','OBL2SCA_MaxFEs_ChangePos'};
%algorithmName={'BA','WOA'};
%algorithmName={'CIBA','CDLOBA','RCBA','SABA','CBA','BA','EPSO','ALCPSO','WOA','MFO','PSO','FA'};
% algorithmName={'SMA','WOA','GWO','MFO','SSA','BA','MVO','GSA','SCA','CS','FA','DE','PSO','ABC'};
% algorithmName={'SMA','WOA','GWO','MFO','BA','SCA','FA','PSO','SSA','MVO','DA'};
% algorithmName={'SMA','WOA','GWO','MFO','BA','SCA','FA','PSO','SSA','MVO','DA'};
% algorithmName={'SMA','WOA','GWO','HHO','BA','CS','DE'};
% algorithmName={'IMVO','MVO','WOA','BA','FA','MFO','GSA','SSA','PSO'};
% algorithmName={'IMVO','OBSCA','ASCA_PSO','m_SCA','IWOA','LWOA','CBA','RCBA','CDLOBA','CEFOA','CIFOA','AMFOA'};
% algorithmName={'IMVO','OBSCA','ASCA_PSO','IWOA','LWOA','CBA','RCBA','CDLOBA','CEFOA','CIFOA','AMFOA'};
% algorithmName={'IMVO','ASCA_PSO','LWOA','CBA','RCBA','CDLOBA','MVO','BA','FA','MFO','GSA','PSO'};
% algorithmName={'IMVO','MVO5_3','MVO5_4','chMVO5','MVO5_2'};
% algorithmName={'IMVO','MVO5_3','MVO5_4','chMVO5','MVO5_2'};
% algorithmName={'EMVO','ASCA_PSO','LWOA','CBA','RCBA','CDLOBA','MVO','BA','FA','MFO','GSA','PSO'};
% algorithmName={'GOLFOA','CIFOA','divideperiod_IFOA','MSFOA','CEFOA','IFOA','SFOA','LGMSFOA','CAEFOA','AMFOA'};
% algorithmName={'CSAMVO','OBSCA','ASCA_PSO','m_SCA','IWOA','LWOA','CBA','RCBA','CDLOBA','CEFOA','CIFOA','AMFOA'};
% algorithmName={'CSAMVO','ASCA_PSO','SCADE','LWOA','CWOA','CBA','RCBA','CDLOBA','CAEFOA','AMFOA'};
% algorithmName={'CSAMVO','sachMVO2','saMVO2','saMVO','chMVO','chMVO2'};
% algorithmName={'CSAMVO','ASCA_PSO','LWOA','CWOA','CBA','RCBA','CDLOBA'};
% algorithmName={'CSAMVO','WOA','GWO','MFO','BA','SCA','FA','PSO','SSA','MVO'};
% algorithmName={'CSAMVO','SAMVO','CMVO','MVO'};
% algorithmName={'UFGWO','SOGWO','GWO'};
% algorithmName={'SOGWO','GWO'};
% algorithmName={'SCAr12','OBSCA','ASCA_PSO','m_SCA','MSCA2','SCADE','CGSCA','Hybrid_SCA_PSO','IWOA','LWOA','CBA','RCBA','CDLOBA'};
% algorithmName={'SCAr12','OBSCA','ASCA_PSO','m_SCA','SCADE','IWOA','LWOA','CBA','RCBA','CDLOBA'};
% algorithmName={'SCAr12CLS','SCAr14OBL','SCAr14OBL2','SCAr14','SCAr12'};
% algorithmName={'SCAr12CLS','SCAr14OBL','SCAr12','SCA'};
% algorithmName={'SCAr12CLS','OBSCA','ASCA_PSO','m_SCA','IWOA','LWOA','CBA','RCBA','CDLOBA'};
% algorithmName={'SCAr12CLS','WOA','GWO','MFO','BA','GSA','SCA','FA','DE','PSO'};
% algorithmName={'SCAr12CLS','OBSCA','ASCA_PSO','m_SCA','IWOA','LWOA','CBA','RCBA','CDLOBA'};
% algorithmName={'SCAr12CLS','DECLS','CGPSO','CLPSO','SADE','JDE'};
% algorithmName={'SCAr12CLS','SCACLS','SCAgCLS','SCAg','SCAR1','SCAr1CLS','SCAR1g','SCA'};
% algorithmName={'SCAr1CLS','SCACLS','SCAR1','SCA'};
% algorithmName={'SCAr1CLS','OBSCA','ASCA_PSO','m_SCA','CBA','RCBA','CDLOBA'};
% algorithmName={'SCAr12CLS','WOA','GWO','MFO','BA','GSA','SCA','FA','PSO'};
% algorithmName={'SM_OL_DE','WOA_SM_DE','WOA_OL_DE','WOA_SM_OL','WOA_DE','WOA_OL','WOA_SM','WOA'};
% algorithmName={'GWOCMAHHO','GWOCMAHHOorder','GWOCMAHHOL','GWOCMALevyBeta','GWOCMAL','GWOCMAC','GWOCMAF','GWOCMACat','GWOCMA','GWOCMA1','GWOCMA2','IncrementalGWO','GWO'};
%  algorithmName={'ILSSA','LEOSSA','ISSA','SSA'};
%algorithmName={'INFO','SMA','WOA','GWO','MFO','SSA','BA','MVO','GSA','SCA','CS','FA','DE','PSO','ABC'};
%algorithmName={'CCSRIME','CCSRIME_01','CCSRIME_02','CCSRIME_03','CCSRIME_04'};
%algorithmName={'CCSRIME','EA4eig','IMODE','JSO','NL_SHADE_RSP'};
algorithmName={'CCSRIME','LSHADE_cnEpSi','IWOA','CLPSO','LSHADE','JSO','RCBA','EPSO','CBA','NL_SHADE_RSP'};
% Flod=10;
Flod=30;

%% perpare xlsfile
timestr=datestr(now,'mm-dd_HH_MM');
dirname=['exp_result/Function23-',algorithmName{1},'-',algorithmName{2},'-',timestr,'-Dim',num2str(dim)];
mkdir(dirname);
filename=[dirname,'/Function23-',timestr];

te= {'F','Algrithm','max','min','mean','std'};
xlsfilename=[filename,'.xlsx'];
xlswrite(xlsfilename, te, 'overall')
startLineNum=2;% the startLineNum of overall sheet to write data


algrithmNum=size(algorithmName,2);
% generate the space of linestyles, MarkerEdgeColors,Markers
nLines = algrithmNum;
basic_linestyles = cellstr(char('-',':','-.','--'));
basic_Markers    = cellstr(char('o','x','+','*','s','d','v','^','<','>','p','h','.'));
MarkerEdgeColors = hsv(nLines);
linestyles       = repmat(basic_linestyles,ceil(nLines/numel(basic_linestyles)),1);
Markers          = repmat(basic_Markers,ceil(nLines/numel(basic_Markers)),1);
%% =======uncomment for specify function===============
% CEC17  107   CEC14 24   CEC05 54   CEC13 79
%Function_name_all={'F1','F2','F3','F5','F7','F8','F9','F10','F11','F12','F13','F14','F18','F20','F21','F22','F23','F26','F31','F33','F35','F42','F45','F46','F50','F51','F53','F59','F62','F65','F66','F76','F89','F92','F95','F96','F97','F100'};



%Function_name_all={'F24','F25','F26','F27','F28','F29','F30','F31','F32','F33','F34','F35','F36','F37','F38','F39','F40','F41','F42','F43','F44','F45','F46','F47','F48','F49','F50','F51','F52','F53',...
% 'F107','F108','F109','F110','F111','F112','F113','F114','F115','F116','F117','F118','F119','F120','F121','F122','F123','F124','F125','F126','F127','F128','F129','F130','F131','F132','F133','F134','F135','F136'};
%  Function_name_all={'F1','F2','F3','F4','F5','F6','F7','F8','F9','F10','F11','F12','F13','F14','F15','F16','F17','F18','F19','F20','F21','F22','F23','F46','F47','F48','F49','F50','F51','F52','F53','F129','F130','F131','F132','F133','F134','F135','F136'};
%Function_name_all={'F1','F2','F3','F4','F5','F6','F7','F8','F9','F10','F11','F12','F13','F46','F47','F48','F49','F50','F51','F52','F53','F127','F128','F129','F130','F131','F132','F133','F134','F135','F136'};

 
%Function_name_all={'F2','F3','F4','F5','F6','F7','F8','F9','F10','F11','F12','F13','F15','F21','F22','F23','F41','F46','F47','F48','F50','F51','F52','F53'};
%Function_name_all={'F1','F2','F3','F4','F5','F6','F7','F8','F9','F10','F11','F12','F13','F14','F15','F16','F17','F18','F19','F20','F21','F22','F23',...
%'F24','F25','F26','F27','F28','F29','F30','F31','F32','F33','F34','F35','F36','F37','F38','F39','F40','F41','F42','F43','F44','F45','F46','F47','F48','F49','F50','F51','F52','F53'};
%  'F107','F108','F109','F110','F111','F112','F113','F114','F115','F116','F117','F118','F119','F120','F121','F122','F123','F124','F125','F126','F127','F128','F129','F130','F131','F132','F133','F134','F135','F136'};
Function_name_all={'F127','F128'};
%Function_name_all={'F107','F108','F109','F110','F111','F112','F113','F114','F115','F116','F117','F118','F119','F120','F121','F122','F123','F124','F125','F126','F127','F128','F129','F130','F131','F132','F133','F134','F135','F136'};
% Function_name_all = {'F1','F2','F3','F4','F5','F6','F7','F8','F9','F10','F11','F12','F13','F14','F15','F16','F17','F18','F19','F20','F21','F22','F23'};
%Function_name_all={'F24','F25','F26','F27','F28','F29','F30','F31','F32','F33','F34','F35','F36','F37','F38','F39','F40','F41','F42','F43','F44','F45','F46','F47','F48','F49','F50','F51','F52','F53'};
 for funcNum=1:size(Function_name_all,2)
     dim = 30;
    Function_name=Function_name_all{funcNum};
    [lb,ub,dim,fhd]=Get_Functions(Function_name,dim);
    display(['----------------',Function_name,'--------------------']);
    Function_name=['F',num2str(funcNum)];
%% =================uncomment for 1-23 function==========   
% for funcNum=107:136
%     dim = 10;
%     Function_name=['F',num2str(funcNum)]; % Name of the test function that can be from F1 to F23
%     [lb,ub,dim,fhd]=Get_Functions(Function_name,dim);
%     display(['----------------',Function_name,'--------------------']);
%% ======================================================  
    % benchmark function
    cg_curves=zeros(algrithmNum,Flod,NumofRecord);
    parfor cflod=1:Flod
        display(['flod',num2str(cflod)]);
        for cnum=1:algrithmNum
            alg_fhd=str2func(algorithmName{cnum});
            [~,cg_curve]=alg_fhd(SearchAgents_no,MaxFEs,lb,ub,dim,fhd);
            cg_curves(cnum,cflod,:)=MySampling(cg_curve,NumofRecord);
        end
    end    
    
    %% write data to excel sheet
     algName_labels=cell(algrithmNum*Flod,1);
     all_curves=zeros(algrithmNum*Flod,NumofRecord);
    folds_labels=repmat(int32(1:Flod)',[algrithmNum,1]);
    for it=1:algrithmNum
        algName_labels((it-1)*Flod+1:(it-1)*Flod+Flod)=algorithmName(it);
        all_curves((it-1)*Flod+1:(it-1)*Flod+Flod,:)=cg_curves(it,:,:);
    end
    xlswrite(xlsfilename, algName_labels, Function_name, 'A1')
    xlswrite(xlsfilename, folds_labels,Function_name, 'B1')
    xlswrite(xlsfilename, all_curves, Function_name, 'C1')
    %write overall
    algName_labels2=algorithmName';
    statistic_values=zeros(algrithmNum,4);
    for it=1:algrithmNum
        statistic_values(it,:)=[max(cg_curves(it,:,end)),min(cg_curves(it,:,end)),mean(cg_curves(it,:,end)),std(cg_curves(it,:,end))];
    end
    funcNum_label=repmat({Function_name},algrithmNum,1);
    xlswrite(xlsfilename, funcNum_label, 'overall', ['A',num2str(startLineNum)])
    xlswrite(xlsfilename, algName_labels2, 'overall', ['B',num2str(startLineNum)])
    xlswrite(xlsfilename, statistic_values, 'overall', ['C',num2str(startLineNum)])
    startLineNum=startLineNum+algrithmNum;
    %% plot cg_curveline
    clf
    set(gcf,'Position',[0,0,1000,600])
    
    for it=1:algrithmNum
        yy(it,:)=mean(all_curves((it-1)*Flod+1:(it-1)*Flod+Flod,:));
    end
    xx=[1:NumofRecord]*(MaxFEs/NumofRecord);
    for it=1:algrithmNum
        semilogy(xx,yy(it,:),[linestyles{it} Markers{it}],'LineWidth', 1.5,'Color',MarkerEdgeColors(it,:));
        hold on;
    end
    hold off;
    set(gcf,'color','white')
    set(gca,'YScale','log','YLimMode','auto')
    title(Function_name)
    xlabel('FEs');
    ylabel('Best Score');
     algorithmName1=strrep(algorithmName,'_','\_');
%     legend(algorithmName1,'Best');
 legend(algorithmName1);
%     legend(algorithmName,'Best');
    legend('boxoff') 
    
    a=findobj(gcf); % get the handles associated with the current figure
    allaxes=findall(a,'Type','axes');
    % alllines=findall(a,'Type','line');
    alltext=findall(a,'Type','text');
    set(allaxes,'FontName','Times','LineWidth',1,'FontSize',14,'FontWeight','bold');
    % set(alllines,'Linewidth',1);
    set(alltext,'FontName','Times','FontSize',14,'FontWeight','bold')
    %
    set(gcf, 'PaperUnits', 'inches');
    % set(gcf, 'PaperUnits', 'centimeters');
    krare=3.5;
    % x_width=krare*1.618 ;
    x_width=krare*5/3 ;
    %  x_width=3*1;
    y_width=krare*4/3;
    set(gcf, 'PaperPosition', [0 0 x_width y_width]); %
    % set(gcf,'PaperUnits','inches','PaperPosition',[0 0 5 4])
    set(gca, ...
        'Box'         , 'on'     , ...
        'TickDir'     , 'in'     , ...
        'TickLength'  , [.02 .02] , ...
        'XMinorTick'  , 'on'      , ...
        'YMinorTick'  , 'on'      , ...
        'YGrid'       , 'on'      , ...
        'XGrid'       , 'off'      , ...
        'XColor'      , [.3 .3 .3], ...
        'YColor'      , [.3 .3 .3], ...
        'LineWidth'   , 1         );
    axis tight
    grid on
    box on
    saveas(gcf,[filename,'-',Function_name,'-carve'],'fig')
    filename1= [filename,'-',Function_name,'-carve'];
    print(filename1,'-dtiff', '-r300'); %<-Save as PNG with 300 DPI
end

%     Orderhao(xlsfilename);
%     pValueToExcelKJ1(xlsfilename,Flod);
%     FridTest3( xlsfilename ,Flod)
%     FridTest4hao( xlsfilename ,Flod)
% Order(xlsfilename);
% pValueToExcelKJ(xlsfilename,Flod);
% FridTest3( xlsfilename ,Flod)
% FridTest4( xlsfilename ,Flod)
Orderhao(xlsfilename);
pValueToExcelhao(xlsfilename,Flod);
FridTest3( xlsfilename ,Flod)
FridTest4( xlsfilename ,Flod)

    toc
    close all