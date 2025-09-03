#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <iomanip>

using namespace std;

struct Point {
    long long x;
    long long y;
    
    Point(long long x_val, long long y_val) : x(x_val), y(y_val) {}
};

class SecretSolver {
private:
    vector<Point> points;
    int n, k;

    // Convert string from given base to decimal with high precision
    long long baseToDecimal(const string& value, int base) {
        long long result = 0;
        long long power = 1;
        
        // Process from right to left
        for (int i = value.length() - 1; i >= 0; i--) {
            char digit = value[i];
            int digitValue;
            
            if (digit >= '0' && digit <= '9') {
                digitValue = digit - '0';
            } else if (digit >= 'a' && digit <= 'z') {
                digitValue = digit - 'a' + 10;
            } else if (digit >= 'A' && digit <= 'Z') {
                digitValue = digit - 'A' + 10;
            } else {
                cout << "Error: Invalid character '" << digit << "'" << endl;
                return 0;
            }
            
            if (digitValue >= base) {
                cout << "Error: Invalid digit '" << digit << "' for base " << base << endl;
                return 0;
            }
            
            result += digitValue * power;
            power *= base;
        }
        return result;
    }

    // Enhanced JSON parser
    void parseJSON(const string& filename) {
        ifstream file(filename);
        if (!file.is_open()) {
            cout << "Error: Cannot open " << filename << endl;
            return;
        }

        string content((istreambuf_iterator<char>(file)), istreambuf_iterator<char>());
        file.close();

        // Parse n and k
        size_t nPos = content.find("\"n\":");
        if (nPos != string::npos) {
            nPos += 4;
            while (content[nPos] == ' ' || content[nPos] == ':') nPos++;
            string nStr = "";
            while (content[nPos] >= '0' && content[nPos] <= '9') {
                nStr += content[nPos++];
            }
            n = stoi(nStr);
        }

        size_t kPos = content.find("\"k\":");
        if (kPos != string::npos) {
            kPos += 4;
            while (content[kPos] == ' ' || content[kPos] == ':') kPos++;
            string kStr = "";
            while (content[kPos] >= '0' && content[kPos] <= '9') {
                kStr += content[kPos++];
            }
            k = stoi(kStr);
        }

        cout << "Parsing: n=" << n << ", k=" << k << endl;

        // Parse all coordinate points
        size_t pos = 0;
        while (true) {
            // Find next point identifier
            size_t quoteStart = content.find("\"", pos);
            if (quoteStart == string::npos) break;
            
            size_t quoteEnd = content.find("\"", quoteStart + 1);
            if (quoteEnd == string::npos) break;
            
            string key = content.substr(quoteStart + 1, quoteEnd - quoteStart - 1);
            
            // Skip non-numeric keys
            if (key == "keys" || key == "n" || key == "k" || key == "base" || key == "value") {
                pos = quoteEnd + 1;
                continue;
            }
            
            // Check if key is numeric (x-coordinate)
            bool isNumeric = true;
            for (char c : key) {
                if (c < '0' || c > '9') {
                    isNumeric = false;
                    break;
                }
            }
            
            if (!isNumeric) {
                pos = quoteEnd + 1;
                continue;
            }
            
            long long x_coord = stoll(key);
            
            // Find the object containing base and value
            size_t objStart = content.find("{", quoteEnd);
            if (objStart == string::npos) break;
            
            size_t objEnd = content.find("}", objStart);
            if (objEnd == string::npos) break;
            
            // Extract base
            size_t basePos = content.find("\"base\":", objStart);
            if (basePos == string::npos || basePos > objEnd) {
                pos = objEnd + 1;
                continue;
            }
            
            basePos += 7;
            while (basePos < content.length() && (content[basePos] == ' ' || content[basePos] == ':' || content[basePos] == '"')) basePos++;
            
            string baseStr = "";
            while (basePos < content.length() && content[basePos] >= '0' && content[basePos] <= '9') {
                baseStr += content[basePos++];
            }
            
            if (baseStr.empty()) {
                pos = objEnd + 1;
                continue;
            }
            
            int base = stoi(baseStr);
            
            // Extract value
            size_t valuePos = content.find("\"value\":", objStart);
            if (valuePos == string::npos || valuePos > objEnd) {
                pos = objEnd + 1;
                continue;
            }
            
            valuePos += 8;
            while (valuePos < content.length() && (content[valuePos] == ' ' || content[valuePos] == ':' || content[valuePos] == '"')) valuePos++;
            
            string value = "";
            while (valuePos < content.length() && content[valuePos] != '"' && content[valuePos] != '}') {
                value += content[valuePos++];
            }
            
            if (value.empty()) {
                pos = objEnd + 1;
                continue;
            }
            
            // Convert and store
            long long y_decimal = baseToDecimal(value, base);
            points.push_back(Point(x_coord, y_decimal));
            
            cout << "Point " << x_coord << ": base " << base << ", value \"" << value << "\" = " << y_decimal << endl;
            
            pos = objEnd + 1;
        }
    }

    // Gaussian elimination with double precision for accuracy
    long long solveMatrix() {
        if (points.size() < k) {
            cout << "Error: Need " << k << " points, only have " << points.size() << endl;
            return 0;
        }

        // Sort points by x-coordinate
        sort(points.begin(), points.end(), [](const Point& a, const Point& b) {
            return a.x < b.x;
        });

        // Use first k points
        vector<Point> selected(points.begin(), points.begin() + k);
        
        cout << "\nSelected " << k << " points for matrix solution:" << endl;
        for (const auto& p : selected) {
            cout << "(" << p.x << ", " << p.y << ")" << endl;
        }

        // Create augmented matrix [A|b] for system Ax = b
        // where A[i][j] = x_i^j and b[i] = y_i
        vector<vector<long double>> matrix(k, vector<long double>(k + 1, 0.0));
        
        for (int i = 0; i < k; i++) {
            long long x = selected[i].x;
            long long y = selected[i].y;
            
            // Fill row: [1, x, x^2, x^3, ..., x^(k-1), y]
            long double x_power = 1.0;
            for (int j = 0; j < k; j++) {
                matrix[i][j] = x_power;
                x_power *= x;
            }
            matrix[i][k] = y; // RHS
        }

        cout << "\nSolving system using Gaussian elimination..." << endl;

        // Forward elimination
        for (int col = 0; col < k; col++) {
            // Find pivot
            int pivotRow = col;
            for (int row = col + 1; row < k; row++) {
                if (abs(matrix[row][col]) > abs(matrix[pivotRow][col])) {
                    pivotRow = row;
                }
            }
            
            // Swap rows if needed
            if (pivotRow != col) {
                swap(matrix[col], matrix[pivotRow]);
            }
            
            // Check for zero pivot
            if (abs(matrix[col][col]) < 1e-15) {
                cout << "Warning: Near-zero pivot detected" << endl;
                continue;
            }
            
            // Eliminate below pivot
            for (int row = col + 1; row < k; row++) {
                long double factor = matrix[row][col] / matrix[col][col];
                for (int j = col; j <= k; j++) {
                    matrix[row][j] -= factor * matrix[col][j];
                }
            }
        }

        // Back substitution
        vector<long double> coefficients(k, 0.0);
        for (int i = k - 1; i >= 0; i--) {
            coefficients[i] = matrix[i][k];
            for (int j = i + 1; j < k; j++) {
                coefficients[i] -= matrix[i][j] * coefficients[j];
            }
            coefficients[i] /= matrix[i][i];
        }

        cout << "\nPolynomial coefficients:" << endl;
        for (int i = 0; i < k; i++) {
            cout << "a" << i << " = " << coefficients[i] << endl;
        }

        // Return constant term (a0)
        long long constant = (long long)round(coefficients[0]);
        cout << "\nConstant term (secret): " << constant << endl;
        
        return constant;
    }

public:
    long long solve(const string& filename) {
        points.clear();
        parseJSON(filename);
        
        if (points.empty()) {
            cout << "No valid points found!" << endl;
            return 0;
        }
        
        cout << "\nTotal points found: " << points.size() << endl;
        return solveMatrix();
    }
};

int main() {
    SecretSolver solver;
    
    cout << "========================================" << endl;
    cout << "    SHAMIR'S SECRET SHARING SOLVER     " << endl;
    cout << "========================================" << endl;
    
    // Test Case 1
    cout << "\n=== TEST CASE 1 ===" << endl;
    long long result1 = solver.solve("test1.json");
    cout << "\n>>> FINAL ANSWER (Test 1): " << result1 << " <<<" << endl;
    
    cout << "\n" << string(40, '-') << endl;
    
    // Test Case 2
    cout << "\n=== TEST CASE 2 ===" << endl;
    long long result2 = solver.solve("test2.json");
    cout << "\n>>> FINAL ANSWER (Test 2): " << result2 << " <<<" << endl;
    
    cout << "\n========================================" << endl;
    cout << "SUMMARY:" << endl;
    cout << "Test 1 Secret: " << result1 << endl;
    cout << "Test 2 Secret: " << result2 << endl;
    cout << "========================================" << endl;
    
    return 0;
}