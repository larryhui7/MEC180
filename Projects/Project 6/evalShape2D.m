function [ShapeFunc2D, ShapeDerZeta1, ShapeDerZeta2] = evalShape2D(pts)
    ShapeFunc2D = [ 1/4.*(1 - pts(:,1)).*(1 - pts(:,2)), 1/4.*(1 + pts(:,1)).*(1 - pts(:,2)),...
                    1/4.*(1 + pts(:,1)).*(1 + pts(:,2)), 1/4.*(1 - pts(:,1)).*(1 + pts(:,2))];
    ShapeDerZeta1 = [ -1/4.*(1 - pts(:,2)), 1/4.*(1 - pts(:,2)), 1/4.*(1 + pts(:,2)), -1/4.*(1 + pts(:,2))];
    ShapeDerZeta2 = [ -1/4.*(1 - pts(:,1)), -1/4.*(1 + pts(:,1)), 1/4.*(1 + pts(:,1)), 1/4.*(1 - pts(:,1))];
end
