#include <iostream>
#include <vector>
#include <complex>
#include <cmath>
#include <chrono>
#include <iomanip>
#include <fstream>
#include <random>

using namespace std;
using namespace chrono;

using Complex = complex<double>;
using Signal = vector<Complex>;

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

Signal DFT(const Signal& x) {
    int N = x.size();
    Signal X(N);
    for (int k = 0; k < N; ++k) {
        X[k] = 0;
        for (int n = 0; n < N; ++n) {
            double angle = -2.0 * M_PI * k * n / N;
            X[k] += x[n] * exp(Complex(0, angle));
        }
    }
    return X;
}


Signal IDFT(const Signal& X) {
    int N = X.size();
    Signal x(N);
    for (int n = 0; n < N; ++n) {
        x[n] = 0;
        for (int k = 0; k < N; ++k) {
            double angle = 2.0 * M_PI * k * n / N;
            x[n] += X[k] * exp(Complex(0, angle));
        }
        x[n] /= N;
    }
    return x;
}


void FFT(Signal& x) {
    int N = x.size();
    if (N <= 1) return;

    Signal even(N / 2), odd(N / 2);
    for (int i = 0; i < N / 2; ++i) {
        even[i] = x[2 * i];
        odd[i] = x[2 * i + 1];
    }

    FFT(even);
    FFT(odd);

    for (int k = 0; k < N / 2; ++k) {
        Complex t = polar(1.0, -2.0 * M_PI * k / N) * odd[k];
        x[k] = even[k] + t;
        x[k + N / 2] = even[k] - t;
    }
}


void IFFT(Signal& x) {
    for (auto& val : x) val = conj(val);
    FFT(x);
    for (auto& val : x) {
        val = conj(val);
        val /= x.size();
    }
}


Signal generateHarmonicSignal(int N) {
    Signal z(N);
    double A = 2.12, B = 0.12;
    int omega1 = 2, omega2 = 183;
    double phi = M_PI / 2;

    for (int j = 0; j < N; ++j) {
        z[j] = A * cos(2.0 * M_PI * omega1 * j / N + phi) +
            B * cos(2.0 * M_PI * omega2 * j / N);
    }
    return z;
}


Signal generatePiecewiseSignal(int N) {
    Signal z(N);
    double A = 2.12, B = 0.12;
    int omega2 = 183;

    default_random_engine generator;
    normal_distribution<double> distribution(0.0, 0.04);

    for (int j = 0; j < N; ++j) {
        if (j < N / 4) {
            z[j] = 0;
        }
        else if (j >= N / 4 && j <= N / 2) {
            double noise = distribution(generator);
            z[j] = A + 0.08 * sin(2.0 * M_PI * 50 * j / N) + noise;
        }
        else if (j > N / 2 && j <= 3 * N / 4) {
            z[j] = 0;
        }
        else {
            double noise = distribution(generator);
            z[j] = A + 0.08 * sin(2.0 * M_PI * 50 * j / N) + noise;
        }

        if (z[j].real() < 0) z[j] = 0;
        if (z[j].real() > 2.5) z[j] = 2.5;
    }
    return z;
}


Signal filterHarmonicSignal(const Signal& z) {
    int N = z.size();

    Signal Z = DFT(z);

    int omega2 = 183;
    int sym_omega2 = N - omega2;

    Z[omega2] = 0.0;
    Z[sym_omega2] = 0.0;

    for (int k = omega2 - 2; k <= omega2 + 2; ++k) {
        if (k >= 0 && k < N) Z[k] = 0.0;
    }
    for (int k = sym_omega2 - 2; k <= sym_omega2 + 2; ++k) {
        if (k >= 0 && k < N) Z[k] = 0.0;
    }

    return IDFT(Z);
}


Signal filterPiecewiseSignal(const Signal& z) {
    int N = z.size();

    Signal Z = DFT(z);

    // Обнуление высоких частот (частоты выше 50)
    for (int k = 50; k < N - 50; ++k) {
        Z[k] = 0.0;
    }

    return IDFT(Z);
}


void saveToCSV(const string& filename, const Signal& original, const Signal& filtered, const Signal& ideal = Signal()) {
    ofstream file(filename);
    if (!file.is_open()) {
        cerr << "Ошибка открытия файла: " << filename << endl;
        return;
    }

    file << "index,original,filtered";
    if (!ideal.empty()) {
        file << ",ideal";
    }
    file << "\n";

    for (size_t i = 0; i < original.size(); ++i) {
        file << i << "," << original[i].real() << "," << filtered[i].real();
        if (!ideal.empty()) {
            file << "," << ideal[i].real();
        }
        file << "\n";
    }

    file.close();
}


void saveSpectrumToCSV(const string& filename, const Signal& Z) {
    ofstream file(filename);
    if (!file.is_open()) {
        cerr << "Ошибка открытия файла: " << filename << endl;
        return;
    }

    file << "m,Re_z_hat,Im_z_hat,Amplitude,Phase\n";

    for (size_t m = 0; m < Z.size(); ++m) {
        double amplitude = abs(Z[m]);
        if (amplitude > 1.0) { 
            double phase = arg(Z[m]);
            file << m << "," << Z[m].real() << "," << Z[m].imag()
                << "," << amplitude << "," << phase << "\n";
        }
    }

    file.close();
}


void printDFTTableBeforeFiltering(const Signal& z, const Signal& Z, int N) {
    cout << "\nТАБЛИЦА DFT (частоты с ненулевыми амплитудами)\n";
    cout << left << setw(10) << "m"
        << setw(15) << "Re(z)"
        << setw(15) << "Re(z)"
        << setw(15) << "Im(z^)"
        << setw(15) << "Амплитуда"
        << setw(15) << "Фаза" << "\n";

    cout << fixed << setprecision(6);

    // Значимые частоты для варианта 24
    vector<int> significant_freqs = { 2, 183, 841, 1022 };

    for (int m : significant_freqs) {
        double amplitude = abs(Z[m]);
        if (amplitude > 1.0) {
            double phase = arg(Z[m]);
            cout << left << setw(10) << m
                << setw(15) << z[m % z.size()].real() 
                << setw(15) << Z[m].real()            
                << setw(15) << Z[m].imag()           
                << setw(15) << amplitude
                << setw(15) << phase << "\n";
        }
    }
}


void printDFTTableAfterFiltering(const Signal& z_filtered, const Signal& Z_filtered, int N) {
    cout << "\nТАБЛИЦА DFT (после обнуления)\n";
    cout << left << setw(10) << "m"
        << setw(15) << "Re(x)"
        << setw(15) << "Re(z)"
        << setw(15) << "Im(z^)"
        << setw(15) << "Амплитуда"
        << setw(15) << "Фаза" << "\n";

    cout << fixed << setprecision(6);

    // Значимые частоты для варианта 24
    vector<int> significant_freqs = { 2, 183, 841, 1022 };

    for (int m : significant_freqs) {
        double amplitude = abs(Z_filtered[m]);
        double phase = arg(Z_filtered[m]);

        cout << left << setw(10) << m
            << setw(15) << z_filtered[m % z_filtered.size()].real()
            << setw(15) << Z_filtered[m].real()
            << setw(15) << Z_filtered[m].imag()
            << setw(15) << amplitude
            << setw(15) << phase << "\n";
    }

}


pair<Signal, Signal> filterHarmonicSignalWithSpectrum(const Signal& z) {
    int N = z.size();

    Signal Z = DFT(z);
    Signal Z_filtered = Z;

  
    int omega2 = 183;
    int sym_omega2 = N - omega2;

    Z_filtered[omega2] = 0.0;
    Z_filtered[sym_omega2] = 0.0;


    for (int k = omega2 - 2; k <= omega2 + 2; ++k) {
        if (k >= 0 && k < N) Z_filtered[k] = 0.0;
    }
    for (int k = sym_omega2 - 2; k <= sym_omega2 + 2; ++k) {
        if (k >= 0 && k < N) Z_filtered[k] = 0.0;
    }

    Signal z_filtered = IDFT(Z_filtered);

    return make_pair(z_filtered, Z_filtered);
}

int main() {
    setlocale(LC_ALL, "Ru");

    int n = 10; 
    int N = pow(2, n);


    Signal z_harmonic = generateHarmonicSignal(N);


    Signal z_harmonic_ideal(N);
    double A = 2.12;
    int omega1 = 2;
    double phi = M_PI / 2;

    for (int j = 0; j < N; ++j) {
        z_harmonic_ideal[j] = A * cos(2.0 * M_PI * omega1 * j / N + phi);
    }


    auto start_dft = high_resolution_clock::now();
    Signal Z_harmonic = DFT(z_harmonic);
    auto stop_dft = high_resolution_clock::now();
    auto time_dft = duration_cast<milliseconds>(stop_dft - start_dft);


    Signal z_harmonic_copy = z_harmonic;
    auto start_fft = high_resolution_clock::now();
    FFT(z_harmonic_copy);
    auto stop_fft = high_resolution_clock::now();
    auto time_fft = duration_cast<milliseconds>(stop_fft - start_fft);


    cout << "Время выполнения:\n";
    cout << "DFT: " << time_dft.count() << " мс\n";
    cout << "FFT: " << time_fft.count() << " мс\n";
    if (time_fft.count() > 0) {
        double speedup = (double)time_dft.count() / time_fft.count();
        cout << "Ускорение FFT/DFT: " << fixed << setprecision(2) << speedup << " раз\n";
    }

    printDFTTableBeforeFiltering(z_harmonic, Z_harmonic, N);



    auto [z_harmonic_filtered, Z_harmonic_filtered] = filterHarmonicSignalWithSpectrum(z_harmonic);


    printDFTTableAfterFiltering(z_harmonic_filtered, Z_harmonic_filtered, N);



    Signal z_piecewise = generatePiecewiseSignal(N);


    Signal Z_piecewise = DFT(z_piecewise);


    Signal z_piecewise_filtered = filterPiecewiseSignal(z_piecewise);

    saveToCSV("piecewise_signal.csv", z_piecewise, z_piecewise_filtered);
    saveSpectrumToCSV("piecewise_spectrum.csv", Z_piecewise);



    ofstream file_full("graph_data.csv");
    if (file_full.is_open()) {
        file_full << "index,original,filtered\n";
        for (int j = 0; j < N; ++j) {
            file_full << j << "," << z_harmonic[j].real() << ","
                << z_harmonic_filtered[j].real() << "\n";
        }
        file_full.close();
        
    }

    cout << "\n";
    
}