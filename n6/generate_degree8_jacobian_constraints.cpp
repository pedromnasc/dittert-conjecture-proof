// Generate invariant degree-eight target and KKT/Jacobian coefficient rows.
//
// This is search infrastructure, not a proof verifier. The output contains
// one row per monomial orbit on the face x[0,0]=x[1,1]=0.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <iterator>
#include <numeric>
#include <set>
#include <string>
#include <vector>

using Monomial = std::array<uint8_t, 8>;
using Permutation = std::array<uint8_t, 34>;
using Matrix6 = std::array<std::array<int, 6>, 6>;

static uint64_t choose_table[42][9];
static int cell_to_var[6][6];
static std::array<std::pair<int, int>, 34> var_to_cell;
static int pair_orbit[34][34];
static std::vector<std::pair<int, int>> pair_orbit_representatives;
static int symmetric_pair_orbit[34][34];
static std::vector<std::pair<int, int>> symmetric_pair_orbit_representatives;
static int triple_orbit[34][34][34];
static std::vector<std::array<int, 3>> triple_orbit_representatives;

static void build_choose_table() {
    for (int n = 0; n <= 41; ++n) {
        choose_table[n][0] = 1;
        for (int k = 1; k <= 8; ++k) {
            if (k > n) choose_table[n][k] = 0;
            else if (k == n) choose_table[n][k] = 1;
            else if (n == 0) choose_table[n][k] = 0;
            else choose_table[n][k] =
                choose_table[n - 1][k - 1] + choose_table[n - 1][k];
        }
    }
}

static uint32_t rank_monomial(const Monomial& monomial) {
    uint64_t rank = 0;
    for (int i = 0; i < 8; ++i) {
        const int strict_value = static_cast<int>(monomial[i]) + i;
        rank += choose_table[strict_value][i + 1];
    }
    assert(rank < choose_table[41][8]);
    return static_cast<uint32_t>(rank);
}

static Monomial unrank_monomial(uint32_t input) {
    uint64_t rank = input;
    std::array<int, 8> strict{};
    int upper = 40;
    for (int i = 8; i >= 1; --i) {
        int value = upper;
        while (value >= i - 1 && choose_table[value][i] > rank) --value;
        assert(value >= i - 1);
        strict[i - 1] = value;
        rank -= choose_table[value][i];
        upper = value - 1;
    }
    assert(rank == 0);
    Monomial monomial{};
    for (int i = 0; i < 8; ++i) {
        const int value = strict[i] - i;
        assert(value >= 0 && value < 34);
        monomial[i] = static_cast<uint8_t>(value);
        if (i) assert(monomial[i - 1] <= monomial[i]);
    }
    return monomial;
}

static std::vector<std::array<int, 4>> permutations4() {
    std::array<int, 4> permutation{2, 3, 4, 5};
    std::vector<std::array<int, 4>> result;
    do {
        result.push_back(permutation);
    } while (std::next_permutation(permutation.begin(), permutation.end()));
    assert(result.size() == 24);
    return result;
}

static void build_variable_maps() {
    for (auto& row : cell_to_var) {
        std::fill(std::begin(row), std::end(row), -1);
    }
    int id = 0;
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) {
            if ((i == 0 && j == 0) || (i == 1 && j == 1)) continue;
            cell_to_var[i][j] = id;
            var_to_cell[id] = {i, j};
            ++id;
        }
    }
    assert(id == 34);
}

static std::vector<Permutation> build_group() {
    const auto permutations = permutations4();
    std::vector<Permutation> group;
    std::set<Permutation> seen;
    for (const auto& row_permutation : permutations) {
        for (const auto& column_permutation : permutations) {
            for (int swap_exceptional = 0; swap_exceptional < 2;
                 ++swap_exceptional) {
                for (int transpose = 0; transpose < 2; ++transpose) {
                    int row_map[6], column_map[6];
                    row_map[0] = swap_exceptional ? 1 : 0;
                    row_map[1] = swap_exceptional ? 0 : 1;
                    column_map[0] = swap_exceptional ? 1 : 0;
                    column_map[1] = swap_exceptional ? 0 : 1;
                    for (int k = 0; k < 4; ++k) {
                        row_map[2 + k] = row_permutation[k];
                        column_map[2 + k] = column_permutation[k];
                    }
                    Permutation map{};
                    for (int variable = 0; variable < 34; ++variable) {
                        auto [i, j] = var_to_cell[variable];
                        int image_i = row_map[i];
                        int image_j = column_map[j];
                        if (transpose) std::swap(image_i, image_j);
                        const int image = cell_to_var[image_i][image_j];
                        assert(image >= 0);
                        map[variable] = static_cast<uint8_t>(image);
                    }
                    if (seen.insert(map).second) group.push_back(map);
                }
            }
        }
    }
    assert(group.size() == 2304);
    return group;
}

static void build_pair_orbits(const std::vector<Permutation>& group) {
    for (auto& row : pair_orbit) {
        std::fill(std::begin(row), std::end(row), -1);
    }
    for (int left = 0; left < 34; ++left) {
        for (int kkt = 0; kkt < 34; ++kkt) {
            if (pair_orbit[left][kkt] >= 0) continue;
            const int orbit = static_cast<int>(pair_orbit_representatives.size());
            pair_orbit_representatives.push_back({left, kkt});
            for (const auto& permutation : group) {
                const int image_left = permutation[left];
                const int image_kkt = permutation[kkt];
                assert(
                    pair_orbit[image_left][image_kkt] < 0
                    || pair_orbit[image_left][image_kkt] == orbit
                );
                pair_orbit[image_left][image_kkt] = orbit;
            }
        }
    }
    assert(pair_orbit_representatives.size() == 21);
}

static void build_symmetric_pair_orbits(
    const std::vector<Permutation>& group
) {
    for (auto& row : symmetric_pair_orbit) {
        std::fill(std::begin(row), std::end(row), -1);
    }
    for (int left = 0; left < 34; ++left) {
        for (int right = left; right < 34; ++right) {
            if (symmetric_pair_orbit[left][right] >= 0) continue;
            const int orbit = static_cast<int>(
                symmetric_pair_orbit_representatives.size()
            );
            symmetric_pair_orbit_representatives.push_back({left, right});
            for (const auto& permutation : group) {
                int image_left = permutation[left];
                int image_right = permutation[right];
                if (image_left > image_right) {
                    std::swap(image_left, image_right);
                }
                assert(
                    symmetric_pair_orbit[image_left][image_right] < 0
                    || symmetric_pair_orbit[image_left][image_right] == orbit
                );
                symmetric_pair_orbit[image_left][image_right] = orbit;
                symmetric_pair_orbit[image_right][image_left] = orbit;
            }
        }
    }
    assert(symmetric_pair_orbit_representatives.size() == 16);
}

static void build_triple_orbits(const std::vector<Permutation>& group) {
    for (auto& matrix : triple_orbit) {
        for (auto& row : matrix) {
            std::fill(std::begin(row), std::end(row), -1);
        }
    }
    for (int left = 0; left < 34; ++left) {
        for (int right = left; right < 34; ++right) {
            for (int kkt = 0; kkt < 34; ++kkt) {
                if (triple_orbit[left][right][kkt] >= 0) continue;
                const int orbit = static_cast<int>(
                    triple_orbit_representatives.size()
                );
                triple_orbit_representatives.push_back({left, right, kkt});
                for (const auto& permutation : group) {
                    int image_left = permutation[left];
                    int image_right = permutation[right];
                    if (image_left > image_right) {
                        std::swap(image_left, image_right);
                    }
                    const int image_kkt = permutation[kkt];
                    assert(
                        triple_orbit[image_left][image_right][image_kkt] < 0
                        || triple_orbit[image_left][image_right][image_kkt]
                            == orbit
                    );
                    triple_orbit[image_left][image_right][image_kkt] = orbit;
                }
            }
        }
    }
    assert(triple_orbit_representatives.size() == 141);
}

static inline bool bit_get(
    const std::vector<uint64_t>& bits, uint32_t index
) {
    return (bits[index >> 6] >> (index & 63)) & 1ULL;
}

static inline void bit_set(std::vector<uint64_t>& bits, uint32_t index) {
    bits[index >> 6] |= 1ULL << (index & 63);
}

static Matrix6 rank_one_kernel(const std::array<int, 6>& vector) {
    Matrix6 kernel{};
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) {
            kernel[i][j] = vector[i] * vector[j];
        }
    }
    return kernel;
}

static Matrix6 gram_ordinary_standard() {
    Matrix6 kernel{};
    for (int i = 2; i < 6; ++i) {
        for (int j = 2; j < 6; ++j) {
            kernel[i][j] = (i == j) ? 3 : -1;
        }
    }
    return kernel;
}

static std::array<Matrix6, 3> component_kernels() {
    return {
        rank_one_kernel({1, -1, 0, 0, 0, 0}),
        rank_one_kernel({2, 2, -1, -1, -1, -1}),
        gram_ordinary_standard(),
    };
}

static bool is_f_edge(const std::array<uint8_t, 6>& edge) {
    bool rows[6] = {false, false, false, false, false, false};
    bool columns[6] = {false, false, false, false, false, false};
    for (uint8_t variable : edge) {
        const auto [i, j] = var_to_cell[variable];
        rows[i] = true;
        columns[j] = true;
    }
    bool all_rows = true;
    bool all_columns = true;
    for (int i = 0; i < 6; ++i) {
        all_rows = all_rows && rows[i];
        all_columns = all_columns && columns[i];
    }
    // R+C-P has coefficient one on the union of the row and column edges:
    // a permutation edge occurs in all three terms and has coefficient 1+1-1.
    return all_rows || all_columns;
}

static bool is_square_free_f_edge(const std::array<uint8_t, 6>& monomial) {
    for (int index = 1; index < 6; ++index) {
        if (monomial[index - 1] == monomial[index]) return false;
    }
    return is_f_edge(monomial);
}

// Coefficient of S*dF/dx_variable-6F at a degree-six monomial.
static int kkt_coefficient(
    uint8_t variable, const std::array<uint8_t, 6>& monomial
) {
    int result = -6 * static_cast<int>(is_square_free_f_edge(monomial));
    for (int position = 0; position < 6; ++position) {
        if (position && monomial[position - 1] == monomial[position]) continue;
        auto edge = monomial;
        edge[position] = variable;
        std::sort(edge.begin(), edge.end());
        result += static_cast<int>(is_square_free_f_edge(edge));
    }
    return result;
}

static int kernel_sum_edge(
    const Matrix6& kernel,
    int left_index,
    const std::array<uint8_t, 6>& edge,
    bool use_columns
) {
    int result = 0;
    for (uint8_t variable : edge) {
        const auto [i, j] = var_to_cell[variable];
        result += kernel[left_index][use_columns ? j : i];
    }
    return result;
}

// Return the coefficient of 6J for one ordered leftover pair (a,t) and edge E.
static std::array<int64_t, 5> jacobian_ordered_pair(
    const std::array<uint8_t, 6>& edge,
    uint8_t a,
    uint8_t t,
    const std::array<Matrix6, 3>& kernels
) {
    const auto [row_a, column_a] = var_to_cell[a];
    const auto [row_t, column_t] = var_to_cell[t];
    std::array<int64_t, 5> result{};
    for (int component = 0; component < 3; ++component) {
        const Matrix6& kernel = kernels[component];
        const int row_row =
            kernel_sum_edge(kernel, row_a, edge, false)
            - 6 * kernel[row_a][row_t];
        const int column_column =
            kernel_sum_edge(kernel, column_a, edge, true)
            - 6 * kernel[column_a][column_t];
        const int row_column =
            kernel_sum_edge(kernel, row_a, edge, true)
            - 6 * kernel[row_a][column_t];
        const int column_row =
            kernel_sum_edge(kernel, column_a, edge, false)
            - 6 * kernel[column_a][row_t];
        // H=-(1/6) sum x K, so these are coefficients of 6J.
        if (component < 2) {
            result[2 * component] = -(row_row + column_column);
            result[2 * component + 1] = -(row_column + column_row);
        } else {
            // Ordinary rows and columns carry standard representations of
            // independent S4 factors. Their cross pairing is not invariant.
            result[4] = -(row_row + column_column);
        }
    }
    return result;
}

struct Constraint {
    int64_t target = 0;
    std::array<int64_t, 5> jacobian{};
    std::array<int64_t, 21> kkt_pairs{};
    std::array<int64_t, 141> kkt_inequalities{};
    std::array<int64_t, 16> hessian{};
    int multinomial = 0;
    int edge_pair_coefficient = 0;
};

static Constraint constraint_for(const Monomial& monomial) {
    Constraint result;
    int counts[34]{};
    std::vector<uint8_t> support;
    for (uint8_t variable : monomial) {
        if (counts[variable]++ == 0) support.push_back(variable);
    }

    static const int factorial[9] = {
        1, 1, 2, 6, 24, 120, 720, 5040, 40320,
    };
    result.multinomial = 40320;
    for (uint8_t variable : support) {
        result.multinomial /= factorial[counts[variable]];
    }

    const auto kernels = component_kernels();

    // Complete invariant degree-two monomial multipliers of the KKT
    // derivative inequalities D_v=6F-S*dF/dx_v >= 0 at a maximizer.
    for (int left = 0; left < 34; ++left) {
        if (counts[left] == 0) continue;
        for (int right = left; right < 34; ++right) {
            if (counts[right] - static_cast<int>(right == left) <= 0) continue;
            std::array<uint8_t, 6> remainder{};
            int position = 0;
            bool removed_left = false;
            bool removed_right = false;
            for (uint8_t variable : monomial) {
                if (variable == left && !removed_left) {
                    removed_left = true;
                    continue;
                }
                if (variable == right && !removed_right) {
                    removed_right = true;
                    continue;
                }
                assert(position < 6);
                remainder[position++] = variable;
            }
            assert(removed_left && removed_right && position == 6);
            for (int kkt = 0; kkt < 34; ++kkt) {
                const int coefficient = -kkt_coefficient(
                    static_cast<uint8_t>(kkt), remainder
                );
                result.kkt_inequalities[
                    triple_orbit[left][right][kkt]
                ] += coefficient;
            }
        }
    }

    const int support_size = static_cast<int>(support.size());
    if (support_size >= 6) {
        for (int i0 = 0; i0 < support_size - 5; ++i0)
        for (int i1 = i0 + 1; i1 < support_size - 4; ++i1)
        for (int i2 = i1 + 1; i2 < support_size - 3; ++i2)
        for (int i3 = i2 + 1; i3 < support_size - 2; ++i3)
        for (int i4 = i3 + 1; i4 < support_size - 1; ++i4)
        for (int i5 = i4 + 1; i5 < support_size; ++i5) {
            std::array<uint8_t, 6> edge{
                support[i0], support[i1], support[i2],
                support[i3], support[i4], support[i5],
            };
            if (!is_f_edge(edge)) continue;

            int leftover_counts[34];
            std::copy(
                std::begin(counts), std::end(counts),
                std::begin(leftover_counts)
            );
            for (uint8_t variable : edge) --leftover_counts[variable];
            std::array<uint8_t, 2> leftover{};
            int position = 0;
            for (int variable = 0; variable < 34; ++variable) {
                for (int multiplicity = 0;
                     multiplicity < leftover_counts[variable];
                     ++multiplicity) {
                    assert(position < 2);
                    leftover[position++] = static_cast<uint8_t>(variable);
                }
            }
            assert(position == 2);

            // At a local maximum, the Hessian is nonpositive along every
            // support-preserving simplex-tangent direction
            // Z_i=x_i(S h_i-H), H=sum_a x_a h_a.  Since F is square-free,
            // -Z^T Hess(F) Z contributes, for each i<j in this F edge,
            // -2*x_edge*(S h_i-H)*(S h_j-H).  Contract its quadratic h-form
            // with each of the 16 invariant symmetric-pair Gram coordinates.
            auto add_q_difference = [&](int i, int p, int j, int q, int scale) {
                result.hessian[symmetric_pair_orbit[i][j]] += scale;
                result.hessian[symmetric_pair_orbit[i][q]] -= scale;
                result.hessian[symmetric_pair_orbit[p][j]] -= scale;
                result.hessian[symmetric_pair_orbit[p][q]] += scale;
            };
            for (int first = 0; first < 6; ++first) {
                for (int second = first + 1; second < 6; ++second) {
                    const int i = edge[first];
                    const int j = edge[second];
                    add_q_difference(
                        i, leftover[0], j, leftover[1], -2
                    );
                    if (leftover[0] != leftover[1]) {
                        add_q_difference(
                            i, leftover[1], j, leftover[0], -2
                        );
                    }
                }
            }

            const auto first = jacobian_ordered_pair(
                edge, leftover[0], leftover[1], kernels
            );
            if (leftover[0] == leftover[1]) {
                result.edge_pair_coefficient += 1;
                result.kkt_pairs[
                    pair_orbit[leftover[0]][leftover[1]]
                ] -= 6;
                for (int k = 0; k < 5; ++k) {
                    result.jacobian[k] += first[k];
                }
            } else {
                result.edge_pair_coefficient += 2;
                result.kkt_pairs[
                    pair_orbit[leftover[0]][leftover[1]]
                ] -= 6;
                result.kkt_pairs[
                    pair_orbit[leftover[1]][leftover[0]]
                ] -= 6;
                const auto second = jacobian_ordered_pair(
                    edge, leftover[1], leftover[0], kernels
                );
                for (int k = 0; k < 5; ++k) {
                    result.jacobian[k] += first[k] + second[k];
                }
            }

            // For x_w x_v(S*dF/dx_v), write the two leftover variables as
            // the variable from S and the multiplier w.  Each v in the
            // square-free F edge contributes once.  When the leftovers are
            // distinct, both ordered assignments occur.
            for (uint8_t kkt : edge) {
                result.kkt_pairs[
                    pair_orbit[leftover[1]][kkt]
                ] += 1;
                if (leftover[0] != leftover[1]) {
                    result.kkt_pairs[
                        pair_orbit[leftover[0]][kkt]
                    ] += 1;
                }
            }
        }
    }

    // Coefficient of 15116544*S^2*G6. Jacobian columns are coefficients of
    // 6J; unrestricted LP variables absorb this harmless common scaling.
    result.target =
        643LL * result.multinomial
        - 15116544LL * result.edge_pair_coefficient;
    return result;
}

int main(int argc, char** argv) {
    const std::string output_path =
        argc > 1 ? argv[1] : "degree8_jacobian_constraints.csv";
    build_choose_table();
    build_variable_maps();
    const auto group = build_group();
    build_pair_orbits(group);
    build_symmetric_pair_orbits(group);
    build_triple_orbits(group);
    const uint32_t total = static_cast<uint32_t>(choose_table[41][8]);
    std::vector<uint64_t> visited(
        (static_cast<uint64_t>(total) + 63) / 64, 0
    );

    std::ofstream output(output_path);
    if (!output) {
        std::cerr << "cannot open output file\n";
        return 2;
    }
    output
        << "rank,m0,m1,m2,m3,m4,m5,m6,m7,multinomial,edgepair,target,"
        << "j_sp_diag,j_sp_cross,j_con_diag,j_con_cross,"
        << "j_std_diag";
    for (const auto& [left, kkt] : pair_orbit_representatives) {
        output << ",kkt_l" << left << "_v" << kkt;
    }
    for (const auto& representative : triple_orbit_representatives) {
        output << ",ineq_l" << representative[0]
               << "_w" << representative[1]
               << "_v" << representative[2];
    }
    for (const auto& [left, right] : symmetric_pair_orbit_representatives) {
        output << ",hess_l" << left << "_w" << right;
    }
    output << '\n';

    uint64_t orbit_count = 0;
    uint64_t relevant_count = 0;
    int64_t minimum_target = 0;
    bool first_target = true;
    for (uint32_t rank = 0; rank < total; ++rank) {
        if (bit_get(visited, rank)) continue;
        const Monomial representative = unrank_monomial(rank);
        for (const auto& permutation : group) {
            Monomial image{};
            for (int i = 0; i < 8; ++i) {
                image[i] = permutation[representative[i]];
            }
            std::sort(image.begin(), image.end());
            bit_set(visited, rank_monomial(image));
        }
        ++orbit_count;

        const Constraint constraint = constraint_for(representative);
        if (constraint.edge_pair_coefficient > 0) ++relevant_count;
        if (first_target || constraint.target < minimum_target) {
            minimum_target = constraint.target;
            first_target = false;
        }

        output << rank;
        for (uint8_t variable : representative) {
            output << ',' << static_cast<int>(variable);
        }
        output << ',' << constraint.multinomial
               << ',' << constraint.edge_pair_coefficient
               << ',' << constraint.target;
        for (int64_t value : constraint.jacobian) output << ',' << value;
        for (int64_t value : constraint.kkt_pairs) output << ',' << value;
        for (int64_t value : constraint.kkt_inequalities) output << ',' << value;
        for (int64_t value : constraint.hessian) output << ',' << value;
        output << '\n';
    }
    output.close();

    std::ofstream metadata(output_path + ".meta.txt");
    metadata << "total_degree8_monomials=" << total << '\n';
    metadata << "group_order=" << group.size() << '\n';
    metadata << "orbit_count=" << orbit_count << '\n';
    metadata << "ordered_pair_orbits="
             << pair_orbit_representatives.size() << '\n';
    metadata << "inequality_triple_orbits="
             << triple_orbit_representatives.size() << '\n';
    metadata << "symmetric_pair_orbits="
             << symmetric_pair_orbit_representatives.size() << '\n';
    metadata << "orbits_containing_F_edge=" << relevant_count << '\n';
    metadata << "minimum_unadjusted_scaled_coefficient="
             << minimum_target << '\n';
    metadata.close();

    std::cout << "wrote " << orbit_count << " orbit constraints to "
              << output_path << "\n";
    return 0;
}
