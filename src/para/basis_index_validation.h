#pragma once

#include <stdexcept>
#include <string>
#include <vector>

namespace DFT_output
{
    inline void validate_basis_indices(
            const std::vector<int>& indices,
            const int n_basis,
            const std::string& label)
    {
        if(n_basis <= 0)
            throw std::invalid_argument(label + " basis dimension is invalid");
        if(indices.empty())
            throw std::invalid_argument(label + " basis index list is empty");

        std::vector<bool> seen(n_basis, false);
        for(const int ibasis : indices)
        {
            if(ibasis < 0 || ibasis >= n_basis)
                throw std::invalid_argument(label + " basis index is out of range");
            if(seen[ibasis])
                throw std::invalid_argument(label + " basis indices must be unique");
            seen[ibasis] = true;
        }
    }
}