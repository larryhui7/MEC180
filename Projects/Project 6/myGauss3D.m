function [wts3D,pts3D] = myGauss3D(p)
    switch p
        case 2
            ptsArray = [0.577350269189626; -0.577350269189626];
            wtsArray = [1; 1];
            
            pts3D = zeros(8,3);
            wts3D = zeros(8,1);
            counter = 1;
            for i = 1:p
                for j = 1:p
                    for k = 1:p
                        pts3D(counter,:)= [ptsArray(i), ptsArray(j), ptsArray(k)];
                        wts3D(counter)= wtsArray(i) * wtsArray(j) * wtsArray(k);
                        counter = counter + 1;
                    end
                end
            end
                
        case 3 
            ptsArray = [0; 0.774596669224148; -0.774596669224148];
            wtsArray = [0.888888888888889; 0.555555555555556; 0.555555555555556];
            
            pts3D = zeros(27,3);
            wts3D = zeros(27,1);
            counter = 1;
            for i= 1:p
                for j= 1:p
                    for k= 1:p
                        pts3D(counter,:)= [ptsArray(i), ptsArray(j), ptsArray(k)];
                        wts3D(counter)= wtsArray(i) * wtsArray(j) * wtsArray(k);
                        counter = counter + 1;
                    end
                end
            end

    end % end switch case
end % end myGauss3D

function [wts2D,pts2D] = myGauss2D(p)

    switch p
        case 2
        
        pts2D = [-0.577350269189626, -0.577350269189626;
                  0.577350269189626, -0.577350269189626;
                  0.577350269189626,  0.577350269189626;
                 -0.577350269189626,  0.577350269189626];
        wts2D = [1;1;1;1];
        
        case 3
        pts2D = [-0.774596669224148, -0.774596669224148;
                 -0.774596669224148,  0;
                 -0.774596669224148,  0.774596669224148;
                                  0, -0.774596669224148;
                                  0, 0;
                                  0,  0.774596669224148;
                  0.774596669224148, -0.774596669224148;
                  0.774596669224148,  0;
                  0.774596669224148,  0.774596669224148];

        wts2D = [  0.555555555555556 * 0.555555555555556;
                   0.555555555555556 * 0.888888888888889;
                   0.555555555555556 * 0.555555555555556;
                   0.888888888888889 * 0.555555555555556;
                   0.888888888888889 * 0.888888888888889;
                   0.888888888888889 * 0.555555555555556;
                   0.555555555555556 * 0.555555555555556;
                   0.555555555555556 * 0.888888888888889;
                   0.555555555555556 * 0.555555555555556];
    end
            
end
