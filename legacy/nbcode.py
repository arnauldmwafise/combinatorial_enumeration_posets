import numpy as np, networkx as nx
from joblib import Parallel, delayed
class PosetProcessor:
    r"""
    A unified processing pipeline for structural, algebraic, and visual analysis
    of Partially Ordered Sets (Posets) mapped into matrix representations.
    """

    @staticmethod
    def isBinary(inputarray):
        """Checks if all elements in the input array are either 0 or 1."""
        return ((inputarray == 0) | (inputarray == 1)).all()

    @classmethod
    def validate_poset_matrix(cls, inputndarray):
        if inputndarray.ndim != 2 or inputndarray.shape[0] != inputndarray.shape[1]:
            return False
        if cls.isBinary(inputndarray) and (np.allclose(inputndarray, np.tril(inputndarray)) or
                                           np.allclose(inputndarray, np.triu(inputndarray))):
            mat = np.matmul(inputndarray, inputndarray)
            return np.array_equal(inputndarray == 0, mat == 0)
        return False

    @classmethod
    def _compute_covering_relations(cls, poset_matrix: np.ndarray, labels: list) -> list[tuple]:
        strict_poset = poset_matrix.copy()
        np.fill_diagonal(strict_poset, 0)
        paths_len_2 = np.matmul(strict_poset, strict_poset)
        covering_mask = (strict_poset == 1) & (paths_len_2 == 0)
        i_indices, j_indices = np.where(covering_mask)
        return [(labels[i], labels[j]) for i, j in zip(i_indices, j_indices)]

    @classmethod
    def compute_stratified_layout(cls, G: nx.DiGraph) -> dict:
        levels = {}
        for node in nx.topological_sort(G):
            incoming = [levels[source] for source, target in G.in_edges(node)]
            levels[node] = max(incoming) + 1 if incoming else 0
        stratified_groups = {}
        for node, level in levels.items():
            stratified_groups.setdefault(level, []).append(node)
        pos = {}
        for y_coord, nodes in stratified_groups.items():
            num_nodes = len(nodes)
            for idx, node in enumerate(sorted(nodes)):
                x_coord = idx / (num_nodes - 1) if num_nodes > 1 else 0.5
                pos[node] = np.array([x_coord, y_coord], dtype=float)
        return pos

    @classmethod
    def visualize_poset_from_triangular_matrix(cls, poset_matrix, labels=None):
        num_indices = poset_matrix.shape[0]
        if labels is None:
            labels = list(range(1, num_indices + 1))
        covering_relations = cls._compute_covering_relations(poset_matrix, labels)
        G = nx.DiGraph()
        G.add_nodes_from(labels)
        G.add_edges_from(covering_relations)
        pos = cls.compute_stratified_layout(G)
        plt.figure(figsize=(6, 5))
        nx.draw_networkx_nodes(G, pos, node_color='lightblue', node_size=700, edgecolors='black')
        nx.draw_networkx_edges(G, pos, arrowsize=20, edge_color='#4c72b0')
        nx.draw_networkx_labels(G, pos, font_size=10, font_weight='bold')
        plt.axis('off')
        plt.show()

    @classmethod
    def get_maximal_elements(cls, poset_matrix):
        """Identifies all maximal elements in the poset represented by the matrix."""
        column_sums = poset_matrix.sum(axis=0)
        return np.where(column_sums == 1)[0].tolist()

    @classmethod
    def get_minimal_elements(cls, poset_matrix):
        """Identifies all minimal elements in the poset represented by the matrix."""
        row_sums = poset_matrix.sum(axis=1)
        return np.where(row_sums == 1)[0].tolist()

    @classmethod
    def compute_dual_poset_matrix(cls, poset_matrix):
        return np.flip(poset_matrix).T

    @classmethod
    def is_not_self_dual(cls, poset_matrix):
        dual = cls.compute_dual_poset_matrix(poset_matrix)
        return not np.array_equal(dual, poset_matrix)

    @classmethod
    def is_trivial_poset(cls, poset_matrix):
        return poset_matrix.shape == (1, 1) and poset_matrix[0, 0] == 1

    @classmethod
    def is_connected_poset(cls, poset_matrix):
        if poset_matrix.size == 0:
            return False
        if poset_matrix.shape[0] == 1:
            return cls.is_trivial_poset(poset_matrix)
        graph = nx.from_numpy_array(poset_matrix)
        return nx.is_connected(graph)

    @classmethod
    def is_semi_right_dualizable(cls, poset_matrix):
        n = poset_matrix.shape[0]
        depth = 0
        while depth < n:
            if np.all(poset_matrix[depth:, depth]):
                depth += 1
            else:
                break
        if depth == 0 or depth == n:
            return False
        submatrix = poset_matrix[depth:, depth:]
        if not cls.is_connected_poset(submatrix):
            is_self_dual = np.array_equal(cls.compute_dual_poset_matrix(submatrix), submatrix)
            if not is_self_dual:
                return True
        return False

    @classmethod
    def is_semi_left_dualizable(cls, poset_matrix):
        n = poset_matrix.shape[0]
        depth = 0
        while depth < n:
            row_idx = n - depth - 1
            if np.all(poset_matrix[row_idx, :row_idx + 1]):
                depth += 1
            else:
                break
        if depth == 0 or depth == n:
            return False
        submatrix = poset_matrix[:-depth, :-depth]
        if not cls.is_connected_poset(submatrix):
            dual_sub = cls.compute_dual_poset_matrix(submatrix)
            if not np.array_equal(dual_sub, submatrix):
                return True
        return False

    @classmethod
    def is_double_dualizable_poset(cls, poset_matrix):
        if poset_matrix.shape[0] <= 2:
            return False
        last_row = poset_matrix[-1]
        first_col = poset_matrix[:, 0]
        if not (np.array_equal(last_row, first_col[::-1]) and
                len(cls.get_maximal_elements(poset_matrix)) == len(cls.get_minimal_elements(poset_matrix))):
            return False
        top_left_sub = poset_matrix[:-1, :-1]
        bottom_right_sub = poset_matrix[1:, 1:]
        if cls.is_semi_right_dualizable(top_left_sub) and cls.is_semi_left_dualizable(bottom_right_sub):
            shared_core_tl = top_left_sub[1:, 1:]
            shared_core_br = bottom_right_sub[:-1, :-1]
            return np.array_equal(shared_core_tl, shared_core_br)
        return False

    @classmethod
    def is_extended_semi_equidualizable(cls, poset_matrix):
        return (cls.is_semi_left_dualizable(poset_matrix) or
                cls.is_semi_right_dualizable(poset_matrix) or
                cls.is_double_dualizable_poset(poset_matrix))

    @classmethod
    def transform_double_to_semi_left(cls, matrix, depth1, depth2):
        n = matrix.shape[0]
        total_depth = depth1 + depth2

        fittings = []
        for s in range(total_depth - 1, -1, -1):
            row = [1] * (n - s) + [0] * s
            fittings.append(row)
        fittings_block = np.array(fittings, dtype=int)

        core = matrix[depth1 : n - depth2, depth1 : n - depth2]
        core_h, core_w = core.shape
        col_padding = np.zeros((core_h, total_depth), dtype=int)

        core_with_padding = np.concatenate((core, col_padding), axis=1)
        result = np.concatenate((core_with_padding, fittings_block), axis=0)
        return result

    @classmethod
    def transform_double_to_semi_right(cls, matrix, depth1, depth2):
        n = matrix.shape[0]
        total_depth = depth1 + depth2

        fittings = []
        for s in range(total_depth):
            row = [0] * s + [1] * (n - s)
            fittings.append(row)
        fittings_block = np.transpose(np.array(fittings, dtype=int))

        core = matrix[depth1:n-depth2, depth1:n-depth2]

        row_padding = np.zeros((total_depth, core.shape[1]), dtype=int)
        right_block = np.concatenate((row_padding, core), axis=0)
        result = np.concatenate((fittings_block, right_block), axis=1)
        return result

    @classmethod
    def transform_semi_left_to_double_dual(cls, matrix, row_depth):
        n = matrix.shape[0]
        m = matrix.shape[1]
        cut_pt = row_depth // 2

        disconn_mat = matrix[:-row_depth, :-row_depth]

        fittings = []
        for t in range(cut_pt - 1, -1, -1):
            row = [1] * (m - t) + [0] * t
            fittings.append(row)
        fittings_array = np.array(fittings, dtype=int)
        fittings_col = np.transpose(fittings_array)

        zeros_top = np.zeros((cut_pt, disconn_mat.shape[1]), dtype=int)
        padded_core = np.concatenate((zeros_top, disconn_mat), axis=0)

        left_block = fittings_col[:fittings_col.shape[0] - cut_pt, :]
        right_margin = np.zeros((left_block.shape[0], cut_pt), dtype=int)
        top_half = np.concatenate((left_block, padded_core, right_margin), axis=1)

        double_dual_matrix = np.concatenate((top_half, fittings_array), axis=0)
        return double_dual_matrix

    @classmethod
    def transform_semi_right_to_double_dual(cls, matrix, row_depth):
        dual_matrix = cls.compute_dual_poset_matrix(matrix)
        double_dual_left_space = cls.transform_semi_left_to_double_dual(dual_matrix, row_depth)
        return cls.compute_dual_poset_matrix(double_dual_left_space)

    @classmethod
    def is_ordinal_sum_decomposable(cls, poset_matrix):
        if poset_matrix.shape == (1, 1) and poset_matrix[0, 0] == 1:
            return True

        level, column = 0, 0
        dim_n = poset_matrix.shape[0]

        while column < dim_n and poset_matrix[-1, column] == 1 and poset_matrix[-2, column] == 1 and dim_n > 2:
            column += 1

        if column > 0:
            need_array = np.ones((column,), dtype=int)
        else:
            while column < dim_n and poset_matrix[-1, column] == 1 and (poset_matrix[-2, 0] != 1 or dim_n == 2):
                column += 1
                if column == dim_n:
                    break

        if 'need_array' in locals() and len(need_array) != 0:
            level += 2
            for s in range(dim_n - 3, -1, -1):
                if np.array_equal(need_array, poset_matrix[s, 0:column]):
                    level += 1
                else:
                    break

            if level == dim_n:
                level -= 1

        effective_column = column - 1 if (column > 1 and level > 1) else column
        return (effective_column + level) == dim_n

    @classmethod
    def get_principal_submatrix(cls, matrix, index_set):
        r"""
        Extracts the principal submatrix defined by a specific set of indices.

        This should be used in poset matrix analysis to isolate the relations
        between a subset of elements (e.g., analyzing a specific component or
        calculating duals of sub-structures).

        Scientific Context
        ------------------
        In algebraic graph theory and matrix representations of posets, isolating the induced
        sub-order of a subset of vertices requires extracting structural minors. Selecting rows
        and columns along identical parameter blocks projects properties down into isolated blocks
        without modifying background elements.

        Args:
            matrix (np.ndarray): The source n x n square matrix.
            index_set (iterable): A set, list, or array of indices to extract.

        Returns:
            np.ndarray: A square submatrix containing only the specified rows and columns.

        Complexity:
            Time: O(k²)
                  Where k is the number of indices in index_set. NumPy performs
                  a vectorized extraction of the k*k elements.
            Space: O(k²)
                   Allocates a new matrix to store the extracted elements.
        """
        indices = list(index_set)
        return matrix[np.ix_(indices, indices)]

    @classmethod
    def is_direct_sum_decomposable(cls, poset_matrix):
        r"""
        Tests if a disconnected poset matrix consists entirely of ordinal sum components.

        This function identifies if a poset is a direct sum (disconnected) where
        every individual connected component satisfies the ordinal sum
        decomposition property.

        Scientific Context
        ------------------
        A disjoint partition or direct sum ($P = P_1 \sqcup P_2 \sqcup \dots \sqcup P_k$) slices an
        incomparable topological domain into discrete graph shards. This property requires that
        the universal set is disconnected, and checks that every isolated island satisfies the serial
        layer parameters of an ordinal sum matrix minor.

        Args:
            poset_matrix (np.ndarray): An n x n binary matrix representing the poset.

        Returns:
            bool: True if the poset is disconnected and all its components are
                  ordinal sums; False otherwise.

        Complexity:
            Time: O(n³)
                  The connectivity check is O(V+E). Extracting submatrices and
                  running ordinal sum checks (O(n²)) for each component leads
                  to a worst-case cubic complexity for dense matrices.
            Space: O(n²)
                   Required for storing the NetworkX graph and the extracted
                   principal submatrices for each component.
        """
        # Direct sum decomposition requires the poset to be disconnected first
        if not cls.is_connected_poset(poset_matrix):
            graph = nx.from_numpy_array(poset_matrix)
            components = list(nx.connected_components(graph))

            # Extract submatrices for each component using internal helper
            submatrices = [cls.get_principal_submatrix(poset_matrix, c) for c in components]

            # Check if every individual component is an ordinal sum
            ordinal_checks = [cls.is_ordinal_sum_decomposable(m) for m in submatrices]

            # Validate that all conditions across all components are True
            return all(ordinal_checks)

        return False

    @classmethod
    def extract_metrics_bundle(cls, matrix: np.ndarray) -> dict:
        trivial = cls.is_trivial_poset(matrix)
        connected = cls.is_connected_poset(matrix)
        not_self_dual = cls.is_not_self_dual(matrix)
        semi_right = cls.is_semi_right_dualizable(matrix)
        semi_left = cls.is_semi_left_dualizable(matrix)
        double_dual = cls.is_double_dualizable_poset(matrix)
        extended_semi = cls.is_extended_semi_equidualizable(matrix)
        ordinal_decomp = cls.is_ordinal_sum_decomposable(matrix)
        direct_decomp = cls.is_direct_sum_decomposable(matrix)

        return {
            "trivial": trivial,
            "connected": connected,
            "disconnected": not connected if matrix.size > 0 else False,
            "non_self_dual": not_self_dual,
            "self_dual": not not_self_dual,
            "semi_right": semi_right,
            "semi_left": semi_left,
            "double_dual": double_dual,
            "extended_semi_equidual": extended_semi,
            "ordinal_sum_decomposable": ordinal_decomp,
            "direct_sum_decomposable": direct_decomp
        }

    @classmethod
    def parallel_analyze_dataset(cls, matrices: list[np.ndarray], n_jobs: int = -1) -> list[dict]:
        return Parallel(n_jobs=n_jobs)(delayed(cls.extract_metrics_bundle)(mat) for mat in matrices)

class PosetOperad:
    """
    High-performance, memory-optimized, and bitpacked computing pipeline
    for finite algebraic poset operads supporting all 9 boundary partition variants.
    """

    @staticmethod
    def matrix_to_bits(matrix: np.ndarray) -> int:
        """Converts a binary square matrix into a fast bitpacked integer signature."""
        flat_bin = matrix.ravel()
        weights = 1 << np.arange(flat_bin.size, dtype=object)
        return int(np.sum(flat_bin * weights))

    @staticmethod
    def bits_to_matrix(signature: int, side_dim: int) -> np.ndarray:
        """Reconstructs a square 2D NumPy array from a bitpacked integer signature."""
        n_elements = side_dim * side_dim
        flat_bin = np.array([(signature >> idx) & 1 for idx in range(n_elements)], dtype='int64')
        return flat_bin.reshape(side_dim, side_dim)

    @classmethod
    def _get_extremal_indices(cls, matrix: np.ndarray) -> tuple[list[int], list[int]]:
        """Fast simultaneous isolation of maximal and minimal nodes using index calculations."""
        col_sums = matrix.sum(axis=0)
        row_sums = matrix.sum(axis=1)
        # Robust scalar unpack fix matching index layout requirements
        max_elements = np.where(col_sums == 1)[0].tolist()
        min_elements = np.where(row_sums == 1)[0].tolist()
        return max_elements, min_elements

    @classmethod
    def compute_operadic_submatrix_V_bitpacked(cls, l_mat, r_mat, i, p, q):
        """Internal bitpacked support for V-block boundary tracking."""
        n, m = p, q
        base_relations_col = l_mat[i:n, i-1]
        v_block = np.zeros((n - i, m), dtype='int64')
        _, min_elements = cls._get_extremal_indices(r_mat)
        if min_elements:
            v_block[:, min_elements] = base_relations_col[:, np.newaxis]
        return v_block

    @classmethod
    def compute_operadic_submatrix_U_bitpacked(cls, l_mat, r_mat, i, p, q):
        """Internal bitpacked support for U-block boundary tracking."""
        row_idx = i - 1
        base_relations = l_mat[row_idx, :row_idx]
        m = q
        u_block = np.zeros((m, row_idx), dtype='int64')
        max_elements, _ = cls._get_extremal_indices(r_mat)
        if max_elements:
            u_block[max_elements] = base_relations
        return u_block

    @classmethod
    def generate_compositions_bitpacked(cls, l_signature: int, r_signature: int,
                                        p: int, q: int, comp_type: str = "general") -> list[int]:
        """
        Executes high-speed operadic composition using packed signatures,
        supporting all nine boundary partition mutations from the order theory framework.
        """
        l_mat = cls.bits_to_matrix(l_signature, p)
        r_mat = cls.bits_to_matrix(r_signature, q)
        output_signatures = []

        for i in range(1, p + 1):
            idx = i - 1
            A11 = l_mat[:idx, :idx]
            A21 = l_mat[i:, i:]

            y1 = np.zeros((idx, q + p - i), dtype='int64')
            y2 = np.zeros((q, p - i), dtype='int64')

            if comp_type == "general":
                A22 = l_mat[i:, :idx]
                row_Ai = l_mat[idx, :idx]
                col_Ai = l_mat[i:, idx]
                Ui = np.outer(np.ones(q, dtype='int64'), row_Ai)
                Vi = np.outer(col_Ai, np.ones(q, dtype='int64'))

            elif comp_type == "minimal":
                A22 = l_mat[i:, :idx]
                row_Ai = l_mat[idx, :idx]
                Ui = np.tile(row_Ai, (q, 1))
                Vi = cls.compute_operadic_submatrix_V_bitpacked(l_mat, r_mat, i, p, q)

            elif comp_type == "maximal":
                A22 = l_mat[i:, :idx]
                Ui = cls.compute_operadic_submatrix_U_bitpacked(l_mat, r_mat, i, p, q)
                col_Ai = l_mat[i:, idx]
                Vi = np.tile(col_Ai[:, np.newaxis], (1, q))

            elif comp_type == "boundary":
                A22 = l_mat[i:, :idx]
                Ui = cls.compute_operadic_submatrix_U_bitpacked(l_mat, r_mat, i, p, q)
                Vi = cls.compute_operadic_submatrix_V_bitpacked(l_mat, r_mat, i, p, q)

            elif comp_type == "total":
                A22 = l_mat[i:, :idx]
                Ui = np.ones((q, idx), dtype='int64')
                Vi = np.ones((p - i, q), dtype='int64')

            elif comp_type == "isolated":
                A22 = np.ones((p - i, idx), dtype='int64')
                Ui = np.zeros((q, idx), dtype='int64')
                Vi = np.zeros((p - i, q), dtype='int64')

            elif comp_type == "pred_dominant":
                A22 = np.ones((p - i, idx), dtype='int64')
                Ui = np.ones((q, idx), dtype='int64')
                Vi = np.zeros((p - i, q), dtype='int64')

            elif comp_type == "succ_dominant":
                A22 = np.ones((p - i, idx), dtype='int64')
                Ui = np.zeros((q, idx), dtype='int64')
                Vi = np.ones((p - i, q), dtype='int64')

            elif comp_type == "fully_isolated":
                A22 = np.zeros((p - i, idx), dtype='int64')
                Ui = np.zeros((q, idx), dtype='int64')
                Vi = np.zeros((p - i, q), dtype='int64')

            full_composed_matrix = np.block([
                [A11, y1],
                [Ui, r_mat, y2],
                [A22, Vi, A21]
            ])
            output_signatures.append(cls.matrix_to_bits(full_composed_matrix))

        return output_signatures

    @classmethod
    def enumerate_operadic_posets_optimized(
        cls, initial_matrices: np.ndarray, insertion_matrices: np.ndarray,
        iterations: int = 1, comp_type: str = "general", n_jobs: int = -1
    ) -> list[int]:
        """Highly optimized, parallelized generation loop tracking unique bitpacked signatures."""
        p_init = initial_matrices.shape[1]
        q_init = insertion_matrices.shape[1]

        current_bases_set = {cls.matrix_to_bits(m) for m in initial_matrices}
        insertion_signatures = [cls.matrix_to_bits(m) for m in insertion_matrices]

        counts_history = []
        p_current = p_init

        for step in range(iterations):
            bases_list = list(current_bases_set)
            tasks = [
                (l_sig, r_sig, p_current, q_init, comp_type)
                for r_sig in insertion_signatures for l_sig in bases_list
            ]
            if not tasks:
                break

            nested_outputs = Parallel(n_jobs=n_jobs, backend="threading")(
                delayed(cls.generate_compositions_bitpacked)(l, r, p, q, t) for l, r, p, q, t in tasks
            )

            current_bases_set = set()
            for sublist in nested_outputs:
                current_bases_set.update(sublist)

            p_current = p_current + q_init - 1
            counts_history.append(len(current_bases_set))
            print(f"[{comp_type.upper()} Iteration {step + 1}] Size: {p_current}x{p_current} | Unique Count: {len(current_bases_set)}")

        return counts_history, current_bases_set, p_current

