function c = VectorProduct(a, b)
% VectorProduct  Compute the cross product of corresponding rows of two three-column arrays.

    c(:, 1) = a(:, 2) .* b(:, 3) - b(:, 2) .* a(:, 3);
    c(:, 2) = b(:, 1) .* a(:, 3) - a(:, 1) .* b(:, 3);
    c(:, 3) = a(:, 1) .* b(:, 2) - b(:, 1) .* a(:, 2);
end
