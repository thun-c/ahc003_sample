#ifdef ONLINE_JUDGE
#define NDEBUG
#else
#endif
constexpr double SAFETY_STOP_TIME = 1.98;

#include <bits/stdc++.h>
#include "lib/matrix.cpp"
#ifdef NDEBUG
#pragma GCC optimize("O3,unroll-loops")
#endif

constexpr int NSEG = 60;

struct HistoryCache
{
    std::array<int, 28> kl;
    std::array<int, 28> kr;
};
// 頂点
struct Vertex
{
    int y;
    int x;

    constexpr bool operator==(const Vertex &v) const
    {
        return v.y == y && v.x == x;
    }
    constexpr bool operator!=(const Vertex &v) const
    {
        return !(*this == v);
    }
};
struct Edge
{
    int i_seg;  // グリッドの行または列を表すセグメント番号（60個の直線. 横エッジは0～29, 縦エッジは30～59）
    int i_elem; // セグメント内での位置を表す。横直線内なら縦方向の小さいほう、縦直線内なら横方向の小さいほう。

    Edge(int i_seg, int i_elem) : i_seg(i_seg), i_elem(i_elem) {}
    Edge(const Vertex &v1, const Vertex &v2) : i_seg(v1.x == v2.x ? v1.x + 30 : v1.y), i_elem(v1.x == v2.x ? std::min(v1.y, v2.y) : std::min(v1.x, v2.x))
    {
        assert(v1.x == v2.x || v1.y == v2.y);
    }
};
struct HistoryEntry
{
    std::vector<Edge> route;
    double c;
    double err;
};
struct GammaParams
{
    static constexpr double gamma0 = 1.5;
    static constexpr double gammap = 2.0;
    static constexpr double gamma(int i)
    {
        double x = 1 - (i / 1000.);
        double ret = gamma0 * std::pow(x, gammap);
        return ret;
    };
};
struct StateForSegment
{
    int s;
    double l;
    double r;
    std::vector<HistoryCache> k;
    std::vector<int> relevant_histories;
    std::array<double, 29> mean_cost;
    std::array<double, 29> var_cost;
    double mean_n;
};
struct PathState
{
    double HX;
};

struct State
{
    std::array<StateForSegment, NSEG> s;
    std::vector<HistoryEntry> history_entries;
    std::vector<double> pred;
    bool safety_stop_mode;
    double current_gamma;
    double get_cost(int vs, int vk, const PathState &path_state, PathState &path_state_out)
    {
        double cost;
        if (safety_stop_mode)
        {
            cost = s[vs].mean_cost[vk];
        }
        else
        {
            // Lower Confidence Bound(LCB)を用いて探索と活用のバランスを取る
            cost = s[vs].mean_cost[vk] - current_gamma * std::sqrt(s[vs].var_cost[vk]);
        }
        return path_state_out.HX = path_state.HX + cost;
    };
};

void addHistory(State &st, HistoryEntry &&h)
{

    for (int i = 0; i < NSEG; i++)
    {
        st.s[i].k.push_back({{}, {}});
    }
    std::array<bool, NSEG> visited{};
    double c = 0;
    for (int j = 0; j < int(h.route.size()); j++)
    {
        if (!visited[h.route[j].i_seg])
        {
            st.s[h.route[j].i_seg].relevant_histories.push_back(st.history_entries.size());
        }
        visited[h.route[j].i_seg] = true;

        for (int k = 0; k < 28; k++)
        {
            if (h.route[j].i_elem <= k)
            {
                st.s[h.route[j].i_seg].k.back().kl[k]++;
            }
            else
            {
                st.s[h.route[j].i_seg].k.back().kr[k]++;
            }
        }
        int k = st.s[h.route[j].i_seg].s;
        if (h.route[j].i_elem <= k)
        {
            c += st.s[h.route[j].i_seg].l;
            //            std::cerr << "#l " << c << " " << st.s[h.route[j].i_seg].l << std::endl;
        }
        else
        {
            c += st.s[h.route[j].i_seg].r;
            //            std::cerr << "#r " << c << " " << st.s[h.route[j].i_seg].r << std::endl;
        }
    }
    st.history_entries.push_back(std::move(h));
    st.pred.push_back(c);
}
template <class Rng>
void resample(State &st, int seg, double initial_edge_sigma, double initial_cost, Rng &rng)
{

    int new_s;
    Matrix<2, 1> lr;
    if (st.s[seg].relevant_histories.empty())
    {
        // 初回はランダムに選択
        new_s = std::uniform_int_distribution{0, 27}(rng);
        lr(0) = std::uniform_int_distribution{1000, 9000}(rng);
        lr(1) = std::uniform_int_distribution{1000, 9000}(rng);
    }
    else
    {
        std::array<double, 28> log_w{};
        std::array<Matrix<2, 2>, 28> a{}; // 事前精度行列（逆分散行列）
        std::array<Matrix<1, 2>, 28> b{}; // 事前平均との積
        std::array<double, 28> c{};
        for (int z = 0; z < 28; z++)
        {
            // セグメントsegの分割点がzだと仮定した時の事前分布を設定
            a[z] = {{{1. / (initial_edge_sigma * initial_edge_sigma), 0.0},
                     {0.0, 1 / (initial_edge_sigma * initial_edge_sigma)}}};
            b[z] = {{{initial_cost / (initial_edge_sigma * initial_edge_sigma), initial_cost / (initial_edge_sigma * initial_edge_sigma)}}};

            c[z] = std::log(std::sqrt(det(a[z]))) - 0.5 * (b[z] * inv(a[z]) * b[z].T())(0, 0);
        }

        for (int t : st.s[seg].relevant_histories)
        {
            const HistoryEntry &h = st.history_entries[t];
            const double err = h.err;
            const double hc = h.c;
            // segment_target: このセグメントが説明すべき観測値
            double segment_target = hc - st.pred[t] + st.s[seg].l * st.s[seg].k[t].kl[st.s[seg].s] + st.s[seg].r * st.s[seg].k[t].kr[st.s[seg].s];
            for (int z = 0; z < 28; z++)
            {
                Matrix<1, 2> klr{{{double(st.s[seg].k[t].kl[z]), double(st.s[seg].k[t].kr[z])}}};
                a[z] += klr.T() * Matrix<1, 1>{{{1. / (err * err)}}} * klr;
                b[z] += Matrix<1, 1>{{{segment_target / (err * err)}}} * klr;
                c[z] += -0.5 * segment_target * segment_target / (err * err);
            }
        }
        double max_w = -1e30;

        for (int z = 0; z < 28; z++)
        {
            log_w[z] = -0.5 * std::log(det(a[z])) + 0.5 * (b[z] * inv(a[z]) * b[z].T())(0, 0) + c[z];
            max_w = std::max(max_w, log_w[z]);
        }

        std::array<double, 28> w{};
        for (int z = 0; z < 28; z++)
        {
            w[z] = std::exp(log_w[z] - max_w);
        }
        constexpr int TRIAL_NUM = 1;
        for (int i = 0; i < TRIAL_NUM; i++)
        {
            new_s = std::discrete_distribution{w.begin(), w.end()}(rng);
            Matrix<2, 2> Sigma = inv(a[new_s]);
            Matrix<2, 1> lr0 = Sigma * b[new_s].T();
            Matrix<2, 2> basis = llt(Sigma);
            lr = lr0 + basis * rand_normal<2>(rng);
            if (lr(0) >= 1000 && lr(0) <= 9000 && lr(1) >= 1000 && lr(1) < 9000)
            {
                break;
            }
            if (i == TRIAL_NUM - 1)
            {
                lr(0) = std::clamp(lr(0), 1000., 9000.);
                lr(1) = std::clamp(lr(1), 1000., 9000.);
            }
        }
    }

    for (int i : st.s[seg].relevant_histories)
    {
        st.pred[i] += (lr(0) * st.s[seg].k[i].kl[new_s] - st.s[seg].l * st.s[seg].k[i].kl[st.s[seg].s]) + (lr(1) * st.s[seg].k[i].kr[new_s] - st.s[seg].r * st.s[seg].k[i].kr[st.s[seg].s]);
    }
    st.s[seg].l = lr(0);
    st.s[seg].r = lr(1);
    st.s[seg].s = new_s;
    for (int i = 0; i < 29; i++)
    {
        double cost = i <= new_s ? lr(0) : lr(1);
        double dmean = (cost - st.s[seg].mean_cost[i]) / (st.s[seg].mean_n + 1);
        st.s[seg].mean_cost[i] += dmean;
        double dvar = (st.s[seg].mean_n * dmean * dmean + (cost - st.s[seg].mean_cost[i]) * (cost - st.s[seg].mean_cost[i]) - st.s[seg].var_cost[i]) / (st.s[seg].mean_n + 1);
        st.s[seg].var_cost[i] += dvar;
        st.s[seg].mean_n += 1;
    }
}

constexpr int H(int y, int x)
{
    assert(y >= 0);
    assert(x >= 0);
    assert(y < 30);
    assert(x < 29);
    return y * 32 + x;
}

constexpr int V(int y, int x)
{
    assert(y >= 0);
    assert(x >= 0);
    assert(y < 29);
    assert(x < 30);
    return y + x * 32 + 32 * 30;
}

constexpr int N = 32 * 30 * 2;

struct SparseVecEntry
{
    int i_elem;
    double v;

    constexpr int i_seg() const { return (std::uint32_t)(i_elem) / 32; }
    constexpr int i_elem_in_seg() const { return (std::uint32_t)(i_elem) % 32; }
};
using SparseVec = std::vector<SparseVecEntry>;

constexpr auto sparsevec_idx_comp = [](const SparseVecEntry &a, const SparseVecEntry &b)
{
    return a.i_elem < b.i_elem;
};

static constexpr int SMALL_DIM_PER_SEG = 2;
static constexpr int SMALL_DIMS = NSEG * SMALL_DIM_PER_SEG;
static constexpr int SMALL_DIMS_EX = (SMALL_DIMS + 7) / 8 * 8;

struct Entry
{
    double d;
    Vertex v;
    char last_op;
    int tie_breaker;

    //    std::string s;
    //    std::vector<int> vars;

    bool operator<(const Entry &e) const
    {
        return d < e.d || (d == e.d && tie_breaker < e.tie_breaker);
    }

    bool operator>(const Entry &e) const
    {
        return d > e.d || (d == e.d && tie_breaker > e.tie_breaker);
    }
};

struct Result
{
    double d;
    std::string str;
    std::vector<Vertex> path;
};

constexpr double DIJKSTRA_MIN_COST = 0;

template <class T, int H, int W>
struct Array2D
{
    std::array<std::array<T, W>, H> data;
    T &operator()(int i, int j)
    {
        assert(i >= 0);
        assert(j >= 0);
        assert(i < H);
        assert(j < W);
        return data[i][j];
    }
    const T &operator()(int i, int j) const
    {
        assert(i >= 0);
        assert(j >= 0);
        assert(i < H);
        assert(j < W);
        return data[i][j];
    }
};

std::mt19937 rng{1235};

struct SimpleEntry
{
    double d;
    Vertex v;

    bool operator<(const SimpleEntry &e) const
    {
        return d < e.d;
    }

    bool operator>(const SimpleEntry &e) const
    {
        return d > e.d;
    }
};

struct ResultWithPathState
{
    double d;
    std::string str;
    std::vector<Vertex> path;
    PathState &pathstate;
};
ResultWithPathState dijkstra_path_dependent(const Vertex &s, const Vertex &t, State &st)
{
    Array2D<double, 30, 30> d;
    for (int y = 0; y < 30; y++)
    {
        for (int x = 0; x < 30; x++)
        {
            d(y, x) = 1e30f;
        }
    }
    Array2D<char, 30, 30> last_op{};
    Array2D<bool, 30, 30> visited{};
    static Array2D<PathState, 30, 30> path_state;

    std::priority_queue<SimpleEntry, std::vector<SimpleEntry>, std::greater<>> Q;

    path_state(s.y, s.x) = PathState{};
    ;
    d(s.y, s.x) = 0;
    last_op(s.y, s.x) = '@';
    Q.push({0, s});

    int count = 0;
    while (!Q.empty())
    {
        auto [d0, v] = Q.top();
        Q.pop();
        if (v.y < 0 || v.x < 0 || v.y >= 30 || v.x >= 30)
        {
            assert(false);
        }
        if (visited(v.y, v.x))
            continue;
        visited(v.y, v.x) = true;

        if (v == t)
        {
            std::vector<Vertex> path;
            constexpr int BUFLEN = 900;
            static std::array<char, BUFLEN + 1> buf{};
            int i = BUFLEN;
            buf[i] = '\0';
            Vertex v1 = v;
            while (true)
            {
                i--;
                path.push_back(v1);
                buf[i] = last_op(v1.y, v1.x);
                switch (buf[i])
                {
                case 'U':
                    v1.y++;
                    break;
                case 'D':
                    v1.y--;
                    break;
                case 'L':
                    v1.x++;
                    break;
                case 'R':
                    v1.x--;
                    break;
                case '\0':
                    assert(false);
                case '@':
                    i++;
                    std::reverse(path.begin(), path.end());
                    return {d0, std::string{buf.data() + i}, std::move(path), path_state(t.y, t.x)};
                }
            }
        }
        count++;
        auto push = [&, &v = v](const Vertex &new_v, auto &&get_var, int seg, int index_in_seg, char op)
        {
            if (new_v.y >= 0 && new_v.x >= 0 && new_v.y < 30 && new_v.x < 30 && !visited(new_v.y, new_v.x))
            {
                PathState pathstate_out;
                double cost = st.get_cost(seg, index_in_seg, path_state(v.y, v.x), pathstate_out);
                if (cost < d(new_v.y, new_v.x))
                {
                    d(new_v.y, new_v.x) = cost;
                    last_op(new_v.y, new_v.x) = op;
                    path_state(new_v.y, new_v.x) = pathstate_out;
                    Q.push({cost, new_v});
                }
            }
        };

        push(
            {v.y - 1, v.x}, [&v = v]
            { return V(v.y - 1, v.x); },
            30 + v.x, v.y - 1, 'U');
        push(
            {v.y + 1, v.x}, [&v = v]
            { return V(v.y, v.x); },
            30 + v.x, v.y, 'D');
        push(
            {v.y, v.x - 1}, [&v = v]
            { return H(v.y, v.x - 1); },
            v.y, v.x - 1, 'L');
        push(
            {v.y, v.x + 1}, [&v = v]
            { return H(v.y, v.x); },
            v.y, v.x, 'R');
    }
    assert(false);
    return {1e30f, "error", {}, path_state(0, 0)};
}

double square(double x) { return x * x; }

//@brief startからendまでの範囲でprogressに応じ、最初に急激に減少、その後緩やかに減少した値をとる
//@param start 開始値
//@param end 終了値
//@param progress 進捗度(0~1)
//@return 進捗に合わせた値
double exponential_decrease(double start, double end, double progress)
{
    return pow(start, 1.0 - progress) * pow(end, progress);
}

int main(int argc, char **argv)
{
    auto safety_start = std::chrono::steady_clock::now();

    std::ios_base::sync_with_stdio(false);

    // 一般に、X ~ Uniform(a, b) のとき、
    // 1. E(X)=(a+b)/2
    // 2. E(X^2)=(a^2+ab+b^2)/3
    // 3. V(X)=E(X^2)-E(X)^2=(a^2+ab+b^2)/3-(a+b)^2/4=(a-b)^2/12
    // である。

    // 今回の問題の入力生成方法
    // 各辺のベースとなる値、つまりHやVは同じ範囲なので、まとめてBとする。
    // D ~ Uniform(100, 2000), B|D ~ Uniform(1000+D, 9000-D)

    // 全分散の法則より、
    // 4. V(B)=E(V(B|D))+V(E(B|D))
    // となる。

    // E(B|D)=(1000+D+9000-D)/2=5000 (1を適用)
    // E(B|D)が定数であることから、
    // 5. V(E(B|D))=0

    // 6. V(B)=E(V(B|D))+0 (4,5を適用)
    //     =E(V(B|D))

    // D ~ Uniform(100, 2000)より、
    // 7. E(D)=(100+2000)/2=1050 (1を適用)
    // 8. E(D^2)=(100^2+100*2000+2000^2)/3=1,403,333.333 (2を適用)

    // 9. V(B)=E(V(B|D)) (6を再掲)
    //     =E((9000-D-(1000+D))^2/12) (3を適用)
    //     =E((8000-2D)^2/12)
    //     =E((8000-2D)^2)/12
    //     =E(64,000,000-32,000D+4D^2)/12
    //     =(64,000,000-E(32,000D)+E(4D^2))/12
    //     =(64,000,000-32,000*1050+4*1,403,333.333)/12 (7,8を適用)
    //     =(64,000,000-33,600,000+5,613,333.332)/12
    //     =3001111.111
    //
    //
    //
    double initial_cost = 5000.f;                       // rand(1000+D,9000−D)の平均値
    double initial_edge_sigma = std::sqrt(3001111.111); // yosssさんの式でつくった分散
    // 観測コストの誤差分散の計算:
    // 観測値 = c × r, r ~ Uniform(0.9, 1.1)
    // 誤差 ε = c(r-1), V(r) = (1.1-0.9)²/12 = 0.04/12 = 1/300
    // V(ε) = c² × V(r) = c² × 1/300
    // よって σ_ε = c × sqrt(1/300)
    double observe_sigma_per_c = std::sqrt(1.f / 300.f);

    // 各辺のD誤差による分散の計算:
    // ε_i|D ~ Uniform(-D, D)なので、V(ε_i|D) = (2D)²/12 = D²/3
    // D ~ Uniform(100, 2000)なので、E[D²] = (100²+100*2000+2000²)/3 = 1,403,333.333
    // 全分散の法則より、V(ε_i) = E[V(ε_i|D)] + V(E[ε_i|D]) = E[D²/3] + V(0) = 1,403,333.333/3 = 467,777.778
    // 標準偏差: σ = √467,777.778
    double observe_sigma_per_len = std::sqrt(467777.778);

    // MCMCの状態のみを管理
    State st{};                    // MCMCの状態全体を初期化
    for (int i = 0; i < NSEG; i++) // 各セグメント（60個の直線）について
    {
        st.s[i].s = 14;           // 区切り位置を中央（14）に設定
        st.s[i].l = initial_cost; // 左（上）側の辺の長さを5000に設定
        st.s[i].r = initial_cost; // 右（下）側の辺の長さを5000に設定
        st.s[i].mean_n = 0;       // 統計計算用のカウンタを0に初期化
        for (int j = 0; j < 29; j++)
        {
            st.s[i].mean_cost[j] = initial_cost; // 各辺の予測コストを5000に初期化
        }
    }
    constexpr auto resample_schedule = [&](int a) constexpr
    {
        return (int)(exponential_decrease(20.0, 4., a / 1000.0));
    };

    st.safety_stop_mode = false;

    for (int a = 0; a < 1000; a++)
    {
        Vertex s, t;

        std::cin >> s.y >> s.x >> t.y >> t.x;

        if ((std::chrono::steady_clock::now() - safety_start).count() * 1e-9 > SAFETY_STOP_TIME)
        {
            st.safety_stop_mode = true;
        }

        st.current_gamma = GammaParams::gamma(a);

        auto [d, str, path, path_state] = dijkstra_path_dependent(s, t, st);

        std::cout << str << std::endl;

        double c;
        std::cin >> c;

        // 時間がまだあれば、MCMCを実行
        if (!st.safety_stop_mode)
        {
            HistoryEntry he{};
            double pred_mcmc = 0;

            for (int i = 0; i < int(path.size()) - 1; i++)
            {
                const Vertex &v1 = path[i];
                const Vertex &v2 = path[i + 1];
                auto e = Edge(v1, v2);
                he.route.push_back(e);
                pred_mcmc += st.s[e.i_seg].mean_cost[e.i_elem];
            }

            double r_mcmc = square(c * 0.1) / 3.f + he.route.size() * square(observe_sigma_per_len);
            he.c = c;
            he.err = std::sqrt(r_mcmc);
            addHistory(st, std::move(he));

            // MCMCリサンプリング
            int resample_n = resample_schedule(a);

            for (int i = 0; i < NSEG; i++)
            {
                st.s[i].mean_n *= 0.;
            }
            for (int b = 0; b < resample_n; b++)
            {
                for (int v = 0; v < NSEG; v++)
                {
                    resample(st, v, initial_edge_sigma, initial_cost, rng);
                }
            }
        }
    }

    return 0;
}
