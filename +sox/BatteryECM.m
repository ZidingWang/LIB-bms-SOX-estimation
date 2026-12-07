classdef BatteryECM
    % Shared SOC-temperature calibration, signed current and SOP reporting times.
    % 共用的 SOC 和温度查表、有符号电流换算及 SOP 计算时长。
    properties (Constant)
        PulseSeconds = [0 1 10 30 60];
    end
    methods (Static)
        function nodes = initialNodes(m)
        % Rows follow the calibration's column-major (SOC, temperature) order.
        % 行索引按标定矩阵列优先排列，先变化 SOC，再变化温度。
        % Effective R0/R1/C1, identified R0/R1/C1, and the three update counts.
        % 依次记录生效和辨识的 R0、R1、C1，以及各参数的更新次数。
        r0=m.r0_Ohm(:);
        r1=m.r1_Ohm(:);
        c1=m.c1_F(:);
        nodes=[r0,r1,c1,r0,r1,c1,zeros(numel(r0),3)];
        end

        function [key,i,j] = nearestNode(m,z,T)
        % For a midpoint choose the lower knot, including roundoff at the tie.
        % 位于中点时选较低节点，并考虑浮点舍入误差。
        i=1; j=1;
        while i<numel(m.soc) && z>(m.soc(i)+m.soc(i+1))/2+4*eps(max(1,abs(z)))
            i=i+1;
        end
        while j<numel(m.temperature_C) && T>(m.temperature_C(j)+m.temperature_C(j+1))/2+4*eps(max(1,abs(T)))
            j=j+1;
        end
        key=i+(j-1)*numel(m.soc);
        end

        function curve = localCurve(m,T,parameters)
        % Build the temperature slice from the effective circuit-parameter tables.
        % 使用生效的电路参数表生成当前温度的查表切片。
        n=numel(m.r0_Ohm);
        assert(numel(parameters)==3*n,'SOX:Map','Expected effective R0, R1 and C1 grids.');
        m.r0_Ohm=reshape(parameters(1:n),size(m.r0_Ohm));
        m.r1_Ohm=reshape(parameters(n+1:2*n),size(m.r1_Ohm));
        m.c1_F=reshape(parameters(2*n+1:3*n),size(m.c1_F));
        curve=sox.BatteryECM.atTemperature(m,T);
        end

        function map = atTemperature(m,T)
        %#codegen
        % Blend the two SOC–OCV cubics with the same temperature weight at every SOC.
        % 先构造两条 SOC–OCV 曲线，再沿温度线性加权，保持 OCV 随 SOC 单调。
        axis=m.temperature_C;
        j=1;
        while j<numel(axis) && T>=axis(j+1), j=j+1; end
        [first,ocvCoefficients]=sox.BatteryECM.ocvCurve(m,j);
        ocv=m.ocv_V(first:end,j);
        rc=[m.r0_Ohm(:,j),m.r1_Ohm(:,j),m.c1_F(:,j)];
        if T>axis(j) && j<numel(axis)
            [rightFirst,rightCoefficients]=sox.BatteryECM.ocvCurve(m,j+1);
            commonFirst=max(first,rightFirst);
            weight=(T-axis(j))/(axis(j+1)-axis(j));
            ocv=(1-weight)*m.ocv_V(commonFirst:end,j)+weight*m.ocv_V(commonFirst:end,j+1);
            ocvCoefficients=(1-weight)*ocvCoefficients(commonFirst-first+1:end,:) + ...
                weight*rightCoefficients(commonFirst-rightFirst+1:end,:);
            first=commonFirst;

            % Circuit parameters retain their PCHIP temperature interpolation.
            % 电路参数仍沿温度轴做 PCHIP 插值。
            firstColumn=max(1,j-1);
            lastColumn=min(numel(axis),j+2);
            columns=firstColumn:lastColumn;
            values=[m.r0_Ohm(:,columns);m.r1_Ohm(:,columns);m.c1_F(:,columns)];
            rc=reshape(pchip(axis(columns),values,T),numel(m.soc),3);
        end
        % Columns 6–9 hold the OCV cubic for the interval starting at each knot.
        % 第 6–9 列保存以当前节点为起点的 OCV 三次多项式系数。
        map=[m.soc(first:end),ocv,rc(first:end,:),[ocvCoefficients;zeros(1,4)]];
        end

        function [first,coefficients] = ocvCurve(m,column)
        %#codegen
        first=1;
        while first<numel(m.soc)-1 && isnan(m.ocv_V(first,column)), first=first+1; end
        c=sox.BatteryECM.polynomials(m.soc(first:end),m.ocv_V(first:end,column));
        coefficients=reshape(c,4,[]).';
        end

        function [v, slope] = atSOC(map,z)
        %#codegen
        % Use the cubic value and its derivative in the EKF Jacobian.
        % 扩展卡尔曼滤波器的雅可比矩阵使用三次插值及其导数。
        z=min(max(z,map(1,1)),map(end,1));
        j=sox.BatteryECM.interval(map(:,1),z);
        rc=sox.BatteryECM.localPolynomial(map(:,1),map(:,3:5),j);
        ocv=sox.BatteryECM.ocvPolynomials(map);
        c=[ocv(:,1,j) rc];
        [v,slope]=sox.BatteryECM.evaluate(c,z-map(j,1));
        if z==map(end,1), v=map(end,2:5); end
        % The discrete RC dynamics need tau, derived after interpolating R1 and C1.
        % 离散 RC 动力学所需的时间常数由插值后的 R1 和 C1 相乘得到。
        slope(4)=slope(3)*v(4)+v(3)*slope(4);
        v(4)=v(3)*v(4);
        end

        function [z,slope] = socFromOCV(map,voltage)
        %#codegen
        % Invert the same temperature-blended OCV curve used in atSOC.
        % 反求 atSOC 所用的同一条温度插值 OCV 曲线。
        z=NaN; slope=NaN;
        if any(diff(map(:,2))<=0), return; end
        v=min(max(voltage,map(1,2)),map(end,2));
        j=sox.BatteryECM.interval(map(:,2),v);
        ocv=sox.BatteryECM.ocvPolynomials(map);
        c=ocv(:,1,j);
        low=0; high=map(j+1,1)-map(j,1);
        if v==map(j,2)
            x=low;
        elseif v==map(j+1,2)
            x=high;
        else
            for iteration=1:42
                mid=(low+high)/2;
                if sox.BatteryECM.evaluate(c,mid)<v, low=mid; else, high=mid; end
            end
            x=(low+high)/2;
        end
        z=map(j,1)+x;
        [~,slope]=sox.BatteryECM.evaluate(c,x);
        end

        function c = ocvPolynomials(map)
        %#codegen
        % Reuse the blended cubics and also accept five-column temperature slices.
        % 复用温度加权后的三次曲线，同时支持五列温度切片。
        if size(map,2)==5
            c=sox.BatteryECM.polynomials(map(:,1),map(:,2));
        else
            c=reshape(map(1:end-1,6:9).',4,1,[]);
        end
        end

        function c = polynomials(axis,values)
        %#codegen
        % Coefficient dimensions are polynomial order, channel and knot interval.
        % 系数维度依次为多项式阶次、通道和节点区间。
        fit=pchip(axis(:).',values.');
        [~,a]=unmkpp(fit);
        padded=zeros(size(a,1),4);
        padded(:,5-size(a,2):4)=a;
        c=reshape(padded.',4,size(values,2),numel(axis)-1);
        end

        function c = localPolynomial(axis,values,j)
        %#codegen
        % Two adjacent intervals supply the slopes at the ends of the requested interval.
        % 相邻区间提供待求区间两个端点的斜率。
        first=max(1,j-1);
        last=min(numel(axis),j+2);
        coefficients=sox.BatteryECM.polynomials(axis(first:last),values(first:last,:));
        c=coefficients(:,:,j-first+1);
        end

        function [value,slope] = evaluate(c,x)
        %#codegen
        value=((c(1,:)*x+c(2,:))*x+c(3,:))*x+c(4,:);
        slope=(3*c(1,:)*x+2*c(2,:))*x+c(3,:);
        end

        function j = interval(knots,x)
        %#codegen
        j=1;
        while j<numel(knots)-1 && x>=knots(j+1), j=j+1; end
        end

        function i = effectiveCurrent(i,etaCharge)
        %#codegen
        % Discharge is positive. Charging Ah are weighted by etaCharge.
        % 放电为正，充电安时量按 etaCharge 加权。
        i = max(i,0) + etaCharge*min(i,0);
        end
    end
end
