#include "quantum_chemistry.h"
#include "../constants.h"
#include "../mpi_environment.h"
#include "../global_variables.h"

#include <mpi.h>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <locale>
#include <stdexcept>
#include <sys/stat.h>
#include <unistd.h>

namespace
{
    std::string impurity_directory(int charge_step, int dmft_step, int q)
    {
        return "dmft/charge_step"+std::to_string(charge_step)+"/dmft_step"
            +std::to_string(dmft_step)+"/impurity"+std::to_string(q)+"/quantum_chemistry";
    }

    std::string shell_quote(const std::string& value)
    {
        std::string result="'";
        for(char c:value) result+=c=='\'' ? "'\\''" : std::string(1,c);
        return result+"'";
    }

    std::string executable_path(const std::string& value)
    {
        if(value.empty()) throw std::runtime_error("Empty quantum-chemistry driver path");
        if(value[0]=='/' || value.find('/')==std::string::npos) return value;
        char* directory=getcwd(nullptr,0);
        if(!directory) throw std::runtime_error("Cannot resolve quantum-chemistry driver path");
        std::string path=std::string(directory)+"/"+value;
        std::free(directory);
        return path;
    }
}

using DFT_plus_DMFT::Matrix;

namespace DMFT
{
    void QuantumChemistry::output(int charge_step,int dmft_step,double mu,input_info& in,
        DFT_output::atoms_info& atom,DFT_output::KS_bands& band,
        const std::vector<std::vector<DFT_plus_DMFT::Matrix>>& Eimp,
        const std::vector<std::vector<std::vector<DFT_plus_DMFT::Matrix>>>& hyb,
        coulomb_tensor& Umat)
    {
        const int nspin=band.nspins();
        if(band.soc() || nspin!=1)
            throw std::runtime_error("quantum-chemistry input currently requires nspin=1 without SOC");

        qc_exe=*(const std::string*)in.parameter("qc_exe");
        const std::string qc_solver=*(const std::string*)in.parameter("qc_solver");
        const int n_bath=*(int*)in.parameter("qc_n_bath");
        const int n_nominal=*(int*)in.parameter("qc_n_nominal");
        const int delta_n=*(int*)in.parameter("qc_delta_n");
        const int nroots=*(int*)in.parameter("qc_nroots");
        const int max_iter=*(int*)in.parameter("qc_max_iter");
        const int max_space=*(int*)in.parameter("qc_max_space");
        const double omega_max=*(double*)in.parameter("qc_omega_max");
        const double beta=*(double*)in.parameter("beta");
        const double unit=GLC::Hartree_to_eV;

        const std::vector<std::string> paths={"dmft", "dmft/charge_step"+std::to_string(charge_step),
            "dmft/charge_step"+std::to_string(charge_step)+"/dmft_step"+std::to_string(dmft_step)};
        for(const auto& path:paths)
            if(mkdir(path.c_str(),0755)!=0 && errno!=EEXIST)
                throw std::runtime_error("Cannot create "+path);

        for(int q=0;q<atom.inequ_atoms();q++)
        {
            const int M=atom.iatom_norb()[atom.ineq_iatom(q)];
            const int N=hyb[q][0].size();
            const std::string impurity=paths.back()+"/impurity"+std::to_string(q);
            const std::string directory=impurity+"/quantum_chemistry";
            if(mkdir(impurity.c_str(),0755)!=0 && errno!=EEXIST)
                throw std::runtime_error("Cannot create "+impurity);
            if(mkdir(directory.c_str(),0755)!=0 && errno!=EEXIST)
                throw std::runtime_error("Cannot create "+directory);

            // Never let a failed run be masked by output from an earlier DMFT step.
            std::remove((directory+"/Sigma.dat").c_str());
            std::remove((directory+"/Gw.out").c_str());

            std::ofstream out(directory+"/input.json");
            if(!out) throw std::runtime_error("Cannot write quantum-chemistry input in "+directory);
            out.imbue(std::locale::classic());
            out << std::setprecision(17);

            out << "{\n";
            out << "  \"n_imp\": " << M << ",\n";
            out << "  \"nspin\": " << nspin << ",\n";
            // C++ beta is in 1/Hartree; divide by the energy unit to write eV^-1.
            // Then beta * omega[0] = pi with omega in eV.
            out << "  \"beta\": " << beta/unit << ",\n";
            out << "  \"mu\": " << mu*unit << ",\n";

            out << "  \"omega\": [";
            for(int n=0;n<N;n++)
                out << (n ? ", " : "") << (2.0*n+1.0)*GLC::PI/beta*unit;
            out << "],\n";

            out << "  \"eimp\": [\n";
            for(int m=0;m<M;m++)
            {
                out << "    [";
                for(int n=0;n<M;n++) out << (n ? ", " : "") << Eimp[q][0](m,n).real()*unit;
                out << "]" << (m+1<M ? "," : "") << '\n';
            }
            out << "  ],\n";

            out << "  \"hyb_real\": [\n";
            for(int m=0;m<M;m++)
            {
                out << "    [";
                for(int n=0;n<N;n++) out << (n ? ", " : "") << hyb[q][0][n](m,m).real()*unit;
                out << "]" << (m+1<M ? "," : "") << '\n';
            }
            out << "  ],\n";

            out << "  \"hyb_imag\": [\n";
            for(int m=0;m<M;m++)
            {
                out << "    [";
                for(int n=0;n<N;n++) out << (n ? ", " : "") << hyb[q][0][n](m,m).imag()*unit;
                out << "]" << (m+1<M ? "," : "") << '\n';
            }
            out << "  ],\n";

            const interaction_tensor& U=Umat.Coulomb_matrix()[q];
            const int L=U.size();
            out << "  \"U\": [\n";
            for(int a=0;a<L;a++)
            {
                out << "    [\n";
                for(int b=0;b<L;b++)
                {
                    out << "      [\n";
                    for(int c=0;c<L;c++)
                    {
                        out << "        [";
                        for(int d=0;d<L;d++) out << (d ? ", " : "") << U[a][b][c][d]*unit;
                        out << "]" << (c+1<L ? "," : "") << '\n';
                    }
                    out << "      ]" << (b+1<L ? "," : "") << '\n';
                }
                out << "    ]" << (a+1<L ? "," : "") << '\n';
            }
            out << "  ],\n";

            out << "  \"qc_solver\": \"" << qc_solver << "\",\n";
            out << "  \"qc_n_bath\": " << n_bath << ",\n";
            out << "  \"qc_n_nominal\": " << n_nominal << ",\n";
            out << "  \"qc_delta_n\": " << delta_n << ",\n";
            out << "  \"qc_nroots\": " << nroots << ",\n";
            out << "  \"qc_max_iter\": " << max_iter << ",\n";
            out << "  \"qc_max_space\": " << max_space << ",\n";
            out << "  \"qc_omega_max\": ";
            if(omega_max>0.0) out << omega_max;
            else out << "null";
            out << ",\n  \"energy_unit\": \"eV\"\n}\n";
            out.close();
            if(!out) throw std::runtime_error("Failed writing quantum-chemistry input");
        }
    }

    void QuantumChemistry::impurities_solving(int charge_step,int dmft_step,
        DFT_output::atoms_info& atom)
    {
        for(int q=0;q<atom.inequ_atoms();q++)
        {
            int status=0;
            if(mpi_rank()==0)
            {
                try {
                    const std::string directory=impurity_directory(charge_step,dmft_step,q);
                    GLV::ofs_running << "  quantum-chemistry impurity" << q << " starts" << std::endl;
                    const std::string command="cd "+shell_quote(directory)+" && "
                        +shell_quote(executable_path(qc_exe))+" input.json > solver.stdout 2>&1";
                    if(std::system(command.c_str())!=0)
                        throw std::runtime_error("Quantum-chemistry solver failed in "+directory
                            +"; inspect solver.log and solver.stdout");
                    GLV::ofs_running << "  quantum-chemistry impurity" << q << " finished" << std::endl;
                }
                catch(const std::exception& error) {
                    std::cerr << error.what() << std::endl;
                    status=1;
                }
            }
            MPI_Request request;
            MPI_Ibcast(&status,1,MPI_INT,0,MPI_COMM_WORLD,&request);
            int finished=0;
            while(!finished)
            {
                MPI_Test(&request,&finished,MPI_STATUS_IGNORE);
                if(!finished) usleep(10000);
            }
            if(status) MPI_Abort(MPI_COMM_WORLD,EXIT_FAILURE);
        }
    }

    void QuantumChemistry::read_functions(const std::string& directory,int M,int N,
        std::vector<std::vector<std::complex<double>>>& S)
    {
        std::ifstream input(directory+"/Sigma.dat");
        if(!input) throw std::runtime_error("Cannot read quantum-chemistry Sigma.dat in "+directory);
        input.imbue(std::locale::classic());
        const double unit=GLC::Hartree_to_eV;
        S.resize(M);
        for(int m=0;m<M;m++) S[m].resize(N);
        for(int n=0;n<N;n++)
        {
            double omega=0.0;
            if(!(input>>omega)) throw std::runtime_error("Wrong number of quantum-chemistry frequencies");
            for(int m=0;m<M;m++)
            {
                double real=0.0, imag=0.0;
                if(!(input>>real>>imag))
                    throw std::runtime_error("Wrong number of quantum-chemistry Sigma columns");
                if(!std::isfinite(real) || !std::isfinite(imag))
                    throw std::runtime_error("Nonfinite quantum-chemistry self-energy");
                S[m][n]=std::complex<double>(real,imag)/unit;
            }
        }
    }

    void QuantumChemistry::read_self_energy(int charge_step,int dmft_step,
        DFT_output::KS_bands& band,input_info& in,DFT_output::atoms_info& atom,
        std::vector<std::vector<std::vector<DFT_plus_DMFT::Matrix>>>& S)
    {
        try {
            const int nspin=band.nspins(),N=*(int*)in.parameter("n_omega");
            if(band.soc() || nspin!=1)
                throw std::runtime_error("quantum-chemistry results require nspin=1 without SOC");
            for(int q=0;q<atom.inequ_atoms();q++)
            {
                const int iatom=atom.ineq_iatom(q),M=atom.iatom_norb()[iatom];
                std::vector<std::vector<std::complex<double>>> s;
                read_functions(impurity_directory(charge_step,dmft_step,q),M,N,s);
                for(int n=0;n<N;n++)
                {
                    std::vector<std::complex<double>> sd(M);
                    for(int m=0;m<M;m++) sd[m]=s[m][n];
                    DFT_output::atoms_info::symmetry_operation_vector(atom.local_sym(),atom.L(iatom),M,sd.data());
                    S[q][0][n].setZero();
                    for(int m=0;m<M;m++) S[q][0][n](m,m)=sd[m];
                }
            }
        }
        catch(const std::exception& error) {
            std::cerr << "quantum-chemistry result: " << error.what() << std::endl;
            MPI_Abort(MPI_COMM_WORLD,EXIT_FAILURE);
        }
    }
}
