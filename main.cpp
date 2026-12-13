#include <iostream>
#include <vector>
#include <string>
#include <algorithm>
#include <stdexcept>
#include <queue>
#include <cmath>
#include <fstream>
#include <ctime>
#include <thread>
#include <mutex>
#include <set>
#include <filesystem>
#include <functional>
#include <cctype>

const double pi = 3.1415926535;

long long compute_hash(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f.is_open()) return -1;
    std::string content((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    return static_cast<long long>(std::hash<std::string>{}(content));
}


void mistake() { throw std::length_error("carbon forms only 4 bonds"); }

std::vector<std::string> split(const std::string& s, char sep)
{
    std::vector<std::string> ans;
    size_t i = 0;
    while (i < s.size())
    {
        std::string cur;
        i++;
        while (i < s.size() && s[i] != sep) {
            cur += s[i]; i++;
        }
        ans.push_back(std::move(cur));
        i++;
    }
    return ans;
}

class Atom
{
public:
    int number = 0;
    int x = 0, y = 0;
    std::vector<int> connection;

    Atom(int _number = 0) : number(_number) {}

    // конструктор восстанавливающий атом по строке
    Atom(int _number, const std::string& s) : number(_number)
    {
        std::vector<std::string> v = split(s, ',');
        for (auto& x : v) connection.push_back(std::stoi(x));
    }

    // добавляет атому новую связь
    void connect(Atom& other)
    {
        connection.push_back(other.number);
        other.connection.push_back(number);
        if (connection.size() > 4 || other.connection.size() > 4) mistake();
    }

    // возвращает количество связей атома
    int size() const { return (int)connection.size(); }

    // возвращает номер i-того связанного атома
    int& operator[](int i) { return connection[i]; }
    int operator[](int i) const { return connection[i]; }

    friend void write_atom(std::ostream& out, const Atom& a);
};

class Molecule
{
public:
    std::vector<int> chiral_atom;
    std::vector<Atom> graph;
    int root1 = -1, root2 = -1;
    std::string AHU;
    std::vector<int> sz;
    int L = 100;
    int x1 = 1000000000, y1 = 1000000000;
    int x2 = -1000000000, y2 = -1000000000;
    double alpha = pi / 6;

    // конструктор метана
    Molecule()
    {
        graph.emplace_back();
        root1 = 0;
        AHU = "()";
    }

    // конструктор присоединяющий к n-ному атому еще один
    Molecule(const Molecule& other, int number)
    {
        graph = other.graph;
        graph.emplace_back((int)other.graph.size());
        graph[number].connect(graph.back());
        sz.resize(graph.size());
        getCentroids();
        if (root2 == -1)
        {
            std::vector<std::string> ahu(graph.size());
            build_AHU(ahu, root1, -1);
            AHU = ahu[root1];
        }
        else
        {
            std::vector<std::string> ahu1(graph.size()), ahu2(graph.size());
            build_AHU(ahu1, root1, -1);
            build_AHU(ahu2, root2, -1);
            AHU = std::min(ahu1[root1], ahu2[root2]);
        }
    }

    // конструктор восстанавливающий молекулу по строке
    Molecule(const std::string& s)
    {
        if (s == "!!")
        {
            graph.emplace_back();
            root1 = 0;
            AHU = "()";
            return;
        }
        std::vector<std::string> v = split(s, '!');
        for (int i = 0; i < (int)v.size(); ++i)
            graph.emplace_back(i, v[i]);
        sz.resize(graph.size());
        getCentroids();
        if (root2 == -1)
        {
            std::vector<std::string> ahu(graph.size());
            build_AHU(ahu, root1, -1);
            AHU = ahu[root1];
        }
        else
        {
            std::vector<std::string> ahu1(graph.size()), ahu2(graph.size());
            build_AHU(ahu1, root1, -1);
            build_AHU(ahu2, root2, -1);
            AHU = std::min(ahu1[root1], ahu2[root2]);
        }
    }

    // запускает все методы после того, как определили, что берем молекулу
    void build()
    {
        give_coordinates();
        chiral_atom.assign(size(), 0);
        for (int i = 0; i < size(); ++i)
        {
            std::string AHUs = chiral_AHU_dfs(i, -1);
            std::vector<std::string> AHUS;
            std::set<std::string> s;
            bool st = true;
            int open = 0;
            for (int j = 1; j < (int)AHUs.size() - 1; ++j)
            {
                open += (AHUs[j] == '(' ? 1 : -1);
                if (open >= 1 && !st) AHUS.back().push_back(AHUs[j]);
                else if (open == 1 && st) { AHUS.push_back("("); st = !st; }
                else if (open == 0) { AHUS.back().push_back(AHUs[j]); st = !st; }
            }
            for (auto& a : AHUS) s.insert(a);
            if (s.size() > 3 || (s.size() == 3 && graph[i].size() == 3))
                chiral_atom[i] = 1;
        }
    }

    std::string chiral_AHU_dfs(int v, int p) const
    {
        std::vector<std::string> children;
        for (int i = 0; i < graph[v].size(); ++i)
        {
            if (graph[v][i] == p) continue;
            children.push_back(chiral_AHU_dfs(graph[v][i], v));
        }
        std::sort(children.begin(), children.end());
        std::string sm;
        for (auto& c : children) sm += c;
        return "(" + sm + ")";
    }

    // dfs для поиска центроида
    void centroid_dfs(int v)
    {
        sz[v] = 1;
        for (int i = 0; i < graph[v].size(); ++i)
        {
            if (sz[graph[v][i]] != 0) continue;
            centroid_dfs(graph[v][i]);
            sz[v] += sz[graph[v][i]];
        }
    }

    // ищет первый центроид
    int getCentroid()
    {
        int v = 0;
        centroid_dfs(v);
        while (true)
        {
            int w = -1;
            for (int i = 0; i < graph[v].size(); ++i)
            {
                if (sz[graph[v][i]] > sz[v]) continue;
                if (2 * sz[graph[v][i]] > (int)graph.size()) { w = graph[v][i]; break; }
            }
            if (w == -1) break;
            v = w;
        }
        return v;
    }

    // определяет оба центроида
    void getCentroids()
    {
        root2 = -1;
        root1 = getCentroid();
        for (int i = 0; i < graph[root1].size(); ++i)
            if (2 * sz[graph[root1][i]] == (int)graph.size())
                root2 = graph[root1][i];
    }

    // определяет AHU для всего графа
    void build_AHU(std::vector<std::string>& AHUv, int v, int p)
    {
        std::vector<std::string> children;
        for (int i = 0; i < graph[v].size(); ++i)
        {
            if (graph[v][i] == p) continue;
            build_AHU(AHUv, graph[v][i], v);
            children.push_back(AHUv[graph[v][i]]);
        }
        std::sort(children.begin(), children.end());
        std::string sm;
        for (auto& c : children) sm += c;
        AHUv[v] = "(" + sm + ")";
    }

    // запускает dfs для определения атомов одного из края диаметра
    void diameter_dfs(int v, int d, int p, std::pair<int, int>& mx) const
    {
        if (mx.first < d) { mx.first = d; mx.second = v; }
        for (int i = 0; i < graph[v].size(); ++i)
            if (graph[v][i] != p) diameter_dfs(graph[v][i], d + 1, v, mx);
    }

    // возвращает массив с номерами вершин диаметра
    std::vector<int> coordinates_bfs(int s, int f) const
    {
        std::vector<int> parent(size()), dist(size(), 1000000000), rez;
        std::queue<int> q;
        parent[s] = -1; dist[s] = 0; q.push(s);
        while (!q.empty())
        {
            int v = q.front(); q.pop();
            for (int i = 0; i < graph[v].size(); ++i)
            {
                int to = graph[v][i];
                if (dist[to] > dist[v] + 1)
                {
                    dist[to] = dist[v] + 1;
                    q.push(to);
                    parent[to] = v;
                }
            }
        }
        int cur = f;
        while (cur != -1) { rez.push_back(cur); cur = parent[cur]; }
        return rez;
    }

    // определяет угол между горизонталью и линией, соединяющей координаты двух атомов
    double get_engle(const Atom& f, const Atom& t) const
    {
        double dx = t.x - f.x, dy = t.y - f.y;
        if (dx == 0 && t.y >= f.y) return pi / 2;
        if (dx == 0 && t.y < f.y) return -pi / 2;
        if (dy == 0 && t.x >= f.x) return 0;
        if (dy == 0 && t.x < f.x) return pi;
        double engle = std::atan(dy / dx);
        if (dx < 0) engle += pi;
        return engle;
    }

    // возвращает индекс вхождения элемента
    int find(const Atom& C, int x) const
    {
        for (int i = 0; i < C.size(); ++i) if (C[i] == x) return i;
        return -1;
    }

    // dfs определяющий координаты каждого атома
    void coordinate_dfs(int v, int p, int st, std::vector<int>& diameter, int dist)
    {
        L--;
        if (p == -1 && graph[v].size())
        {
            graph[v].x = 0; graph[v].y = 0;
            graph[graph[v][0]].x = graph[v].x + L * std::cos(alpha + 2 * alpha * (st == 0 ? -1 : 1));
            graph[graph[v][0]].y = graph[v].y + L * std::sin(alpha + 2 * alpha * (st == 0 ? -1 : 1));
            coordinate_dfs(graph[v][0], v, !st, diameter, 1);
            return;
        }
        int used = 0;
        int next_diam = find(graph[v], diameter[dist]);
        if (next_diam != -1)
        {
            double fi = get_engle(graph[p], graph[v]);
            double _fi = 2 * pi - fi;
            graph[graph[v][next_diam]].x = graph[v].x + L * std::cos((-2 * alpha + fi) * (!st) + (2 * alpha - _fi) * (st));
            graph[graph[v][next_diam]].y = graph[v].y + L * std::sin((-2 * alpha + fi) * (!st) + (2 * alpha - _fi) * (st));
            coordinate_dfs(graph[v][next_diam], v, !st, diameter, dist + 1);
            used++;
        }
        for (int i = 0; i < graph[v].size(); ++i)
        {
            if (graph[v][i] == p || graph[v][i] == next_diam) continue;
            double fi = get_engle(graph[p], graph[v]);
            double _fi = 2 * pi - fi;
            if (used == 0)
            {
                graph[graph[v][i]].x = graph[v].x + L * std::cos((-2 * alpha + fi) * (!st) + (2 * alpha - _fi) * (st));
                graph[graph[v][i]].y = graph[v].y + L * std::sin((-2 * alpha + fi) * (!st) + (2 * alpha - _fi) * (st));
                coordinate_dfs(graph[v][i], v, !st, diameter, dist + 1);
            }
            else if (used == 1)
            {
                graph[graph[v][i]].x = graph[v].x + L * std::cos((pi / 2 + fi - 2 * alpha) * (!st) + (-pi / 2 - _fi + 2 * alpha) * (st));
                graph[graph[v][i]].y = graph[v].y + L * std::sin((pi / 2 + fi - 2 * alpha) * (!st) + (-pi / 2 - _fi + 2 * alpha) * (st));
                coordinate_dfs(graph[v][i], v, !st, diameter, dist + 1);
            }
            else if (used == 2)
            {
                graph[graph[v][i]].x = graph[v].x + L * std::cos((-pi / 2 + fi) * (!st) + (pi / 2 - _fi) * (st));
                graph[graph[v][i]].y = graph[v].y + L * std::sin((-pi / 2 + fi) * (!st) + (pi / 2 - _fi) * (st));
                coordinate_dfs(graph[v][i], v, st, diameter, dist + 1);
            }
            used++;
        }
    }

    // задает координаты атомам
    void give_coordinates()
    {
        std::pair<int, int> edge1 = {0, 0}, edge2 = {0, 0};
        diameter_dfs(root1, 0, -1, edge1);
        diameter_dfs(edge1.second, 0, -1, edge2);
        std::vector<int> diameter = coordinates_bfs(edge1.second, edge2.second);
        coordinate_dfs(edge2.second, -1, 0, diameter, 0);
        int x0 = 0, y0 = 0;
        for (int i = 0; i < size(); i++) { x0 = std::min(graph[i].x, x0); y0 = std::min(graph[i].y, y0); }
        for (int i = 0; i < size(); i++) { graph[i].x -= x0; graph[i].y -= y0; }
        for (int i = 0; i < size(); i++)
        {
            x1 = std::min(x1, graph[i].x);
            y1 = std::min(y1, graph[i].y);
            x2 = std::max(x2, graph[i].x);
            y2 = std::max(y2, graph[i].y);
        }
    }

    // возвращает количество атомов в молекуле
    int size() const { return (int)graph.size(); }

    // возвращает ссылку i-тый атом
    Atom& operator[](int i) { return graph[i]; }
    const Atom& operator[](int i) const { return graph[i]; }

    bool operator==(const Molecule& other) const
    {
        return AHU == other.AHU;
    }

    // возвращает строку с координатами атомов
    std::string coordinates() const
    {
        std::string s = "[";
        for (const auto& a : graph) s += "[" + std::to_string(a.x) + ", " + std::to_string(a.y) + "], ";
        s += "]";
        return s;
    }

    // возвращает строку со списком смежности
    std::string connectivity() const
    {
        std::string s = "[";
        for (const auto& a : graph)
        {
            s += "[";
            for (int x : a.connection) s += std::to_string(x) + ", ";
            s += "], ";
        }
        s += "]";
        return s;
    }

    friend void write_molecule(std::ostream& out, const Molecule& m);
};

class Molecule_container;

void write_layer(std::ostream& out, const Molecule_container& c, int layer);

void generate_molecule(const std::vector<std::vector<Molecule>>& molecules, std::vector<Molecule>& prepear_molecules, int i, int j);

void clean_molecules(std::vector<Molecule>& prepear_molecules, std::vector<Molecule>& clear_molecules);


class Page
{
public:
    std::string s;
    int y_max = 0;

    // dfs для записи в s координат линий в формате для svg
    void draw_dfs(int v, int p, const Molecule& mol, int rx, int ry, int number)
    {
        for (int i = 0; i < mol[v].size(); ++i)
        {
            if (mol[v][i] == p) continue;
            s += "<line x1=\"";
            s += std::to_string(mol[v].x + rx);
            s += "\" y1=\"";
            s += std::to_string(mol[v].y + ry);
            s += "\" x2=\"";
            s += std::to_string(mol[mol[v][i]].x + rx);
            s += "\" y2=\"";
            s += std::to_string(mol[mol[v][i]].y + ry);
            s += "\" ";
            s += "id=\"" + std::to_string(number) + "_" + std::to_string(v) + "_" + std::to_string(mol[v][i]) + "\" ";
            s += "/>\n";
            if (mol.chiral_atom[v])
            {
                s += "<text x=\"";
                s += std::to_string(mol[v].x + rx - 5);
                s += "\" y=\"";
                s += std::to_string(mol[v].y + ry - 5);
                s += "\" font-size=\"25\" ";
                s += "id=\"" + std::to_string(number) + "_" + std::to_string(v) + "_" + std::to_string(mol[v][i]) + "_h" + "\" ";
                s += ">*</text>\n";
            }
            draw_dfs(mol[v][i], v, mol, rx, ry, number);
        }
    }

    // заполняет файл координатами линий в формате svg
    void read_molecules(const std::vector<Molecule>& molecules)
    {
        s = "";
        int rx = 0, ry = 0, dy = 0;
        for (int i = 0; i < (int)molecules.size(); ++i)
        {
            if (molecules[i].x2 + rx > 1500) { rx = 0; ry += dy + 25; dy = 0; }
            draw_dfs(0, -1, molecules[i], rx, ry, i);
            dy = std::max(dy, molecules[i].y2);
            rx += molecules[i].x2 + 25;
            s += '\n';
            y_max = std::max(y_max, ry + dy);
        }
        std::string lines = s;

        std::string data = "let molecules = [";
        for (const auto& mol : molecules)
        {
            data += "{chiral: [";
            for (int c : mol.chiral_atom) data += std::to_string(c) + ", ";
            data += "], \n";
            data += "x2: " + std::to_string(mol.x2) + ",";
            data += "y2: " + std::to_string(mol.y2) + ",";
            data += "coordinates: " + mol.coordinates() + ",";
            data += "connectivity: " + mol.connectivity();
            data += "},";
        }
        data += "];";

        std::ifstream tpl("page_base.html");
        std::string tpl_s, tmp;
        while (std::getline(tpl, tmp)) tpl_s += tmp + "\n";
        tpl.close();

        size_t pos;
        if ((pos = tpl_s.find("{{MOLECULE_LINES}}")) != std::string::npos)
            tpl_s.replace(pos, 18, lines);
        if ((pos = tpl_s.find("{{MOLECULES_DATA}}")) != std::string::npos)
            tpl_s.replace(pos, 18, data);
        if ((pos = tpl_s.find("{{Y_MAX}}")) != std::string::npos)
            tpl_s.replace(pos, 9, std::to_string(y_max));

        s = tpl_s;
    }
};

class Unite_page
{
public:
    std::string s;
    Unite_page(int n)
    {
        s = "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"UTF-8\">\n";
        s += "<title>Document</title>\n<style>\n";
        for (int i = 0; i < n; ++i)
        {
            s += "#C" + std::to_string(i + 1) + " { position: fixed; top: " +
                 std::to_string(10 + i * 5) + "%; left: 40%; height: 5%; width: 20%; font-size: 1em; }\n";
        }
        s += "</style>\n</head>\n<body>\n";
        for (int i = 0; i < n; ++i)
        {
            s += "<form id=\"C" + std::to_string(i + 1) + "\" action=\"./pages/C" + std::to_string(i + 1) + ".html\">\n";
            s += "<input id=\"C" + std::to_string(i + 1) + "\" type=\"submit\" value=\"C" + std::to_string(i + 1) + "\" />\n";
            s += "</form>\n";
        }
        s += "</body>\n</html>\n";
    }
};


class Molecule_container
{
public:
    std::vector<std::vector<Molecule>> molecules;
    std::vector<int> correct_amount = {1, 1, 1, 2, 3, 5, 9, 18, 35, 75, 159, 355, 802, 1858, 4347, 10359, 24894, 60523, 148284, 366319, 910726, 2278658, 5731580, 14490245, 36797588};
    int n;
    int m;
    std::clock_t tStart;
    std::ifstream in;
    std::ofstream out;

    Molecule_container(int _n, int _m, const std::string& s_arg = "")
    {
        n = _n;
        m = _m;
        tStart = std::clock();

        std::string href = "skeletons.txt";
        in.open(href.c_str());
        if (!in.is_open())
            std::cerr << "[info] skeletons.txt not found, starting from scratch\n";
        std::string s;
        in >> s;
        in.close();
        out.open(href.c_str(), std::ios::app);
        if (!out.is_open())
            std::cerr << "[ERROR] cannot open skeletons.txt for writing\n";

        std::vector<std::string> v = split(s, '$');
        for (int i = 0; i < (int)v.size(); ++i)
        {
            molecules.push_back(std::vector<Molecule>());
            std::vector<std::string> r = split(v[i], '?');
            for (int j = 0; j < (int)r.size(); ++j)
                molecules[i].push_back(Molecule{r[j]});
        }

        if (s.empty())
        {
            molecules.resize(1);
            molecules[0].emplace_back();
            out << "$?!!?$";
        }

        if ((int)molecules.size() > n)
            molecules.resize(n);

        int limit = std::min((int)molecules.size(), n);
        for (int i = 1; i < limit; ++i)
        {
            build_layer(i);
            draw_layer(i);
            molecules[i - 1].clear();
        }

        step_generation();

        out.close();

        std::cout << "полное время: " << 1.0 * (std::clock() - tStart) / CLOCKS_PER_SEC << std::endl << std::endl;
    }

    void step_generation()
    {
        for (int i = (int)molecules.size(); i < n; ++i)
        {
            generate_layer_skelets(i);
            write_layer(out, *this, i);
            build_layer(i);
            draw_layer(i);
            molecules[i - 1].clear();
        }
    }

    void generate_layer_skelets(int i)
    {
        molecules.resize(molecules.size() + 1);
        std::vector<Molecule> prepear_molecules;
        for (int j = 0; j < (int)molecules[i - 1].size(); j += m)
        {
            std::vector<std::thread> th;
            for (int l = 0; l < m && j + l < (int)molecules[i - 1].size(); ++l)
                th.emplace_back(generate_molecule, std::ref(molecules), std::ref(prepear_molecules), i, j + l);
            for (auto& t : th) t.join();
        }
        clean_molecules(prepear_molecules, molecules[i]);
    }

    void build_layer(int i)
    {
        for (int j = 0; j < (int)molecules[i].size(); j += m)
        {
            std::vector<std::thread> th;
            for (int l = 0; l < m && j + l < (int)molecules[i].size(); ++l)
                th.emplace_back(&Molecule::build, &molecules[i][j + l]);
            for (auto& t : th) t.join();
        }
    }

    void draw_layer(int i)
    {
        Page page;
        page.read_molecules(molecules[i]);

        std::string s = "pages/C";
        s += std::to_string(i + 1);
        s += ".html";
        std::ofstream file(s);
        if (!file.is_open())
        {
            std::cerr << "[ERROR] cannot open " << s << " for writing\n";
            return;
        }
        file << page.s;
        file.close();

        Unite_page unite_page(i + 1);
        std::ofstream idx("index.html");
        idx << unite_page.s;
        idx.close();
        std::cout << "C" << i + 1 << ": найдено " << molecules[i].size() << " из " << (i < correct_amount.size() ? std::to_string(correct_amount[i]) : std::string("...")) << " изомеров" << "   ";
        std::cout << "время: " << 1.0 * (std::clock() - tStart) / CLOCKS_PER_SEC << std::endl;
    }

    friend void write_layer(std::ostream& out, const Molecule_container& c, int layer);
};


void write_atom(std::ostream& out, const Atom& a)
{
    out << '!';
    for (int c : a.connection) out << ',' << c << ',';
    out << '!';
}

void write_molecule(std::ostream& out, const Molecule& mol)
{
    out << '?';
    for (const Atom& a : mol.graph) write_atom(out, a);
    out << '?';
}

void write_layer(std::ostream& out, const Molecule_container& c, int layer)
{
    out << '$';
    for (const Molecule& mol : c.molecules[layer]) write_molecule(out, mol);
    out << '$';
}


std::mutex mtx;

void generate_molecule(const std::vector<std::vector<Molecule>>& molecules, std::vector<Molecule>& prepear_molecules, int i, int j)
{
    for (int k = 0; k < (int)molecules[i - 1][j].size(); ++k)
    {
        if (molecules[i - 1][j][k].size() > 3) continue;
        std::lock_guard<std::mutex> lock(mtx);
        prepear_molecules.emplace_back(molecules[i - 1][j], k);
    }
}

void clean_molecules(std::vector<Molecule>& prepear_molecules, std::vector<Molecule>& clear_molecules)
{
    if (prepear_molecules.empty()) return;
    std::sort(prepear_molecules.begin(), prepear_molecules.end(),
         [](const Molecule& a, const Molecule& b) { return a.AHU < b.AHU; });
    auto last = std::unique(prepear_molecules.begin(), prepear_molecules.end());
    prepear_molecules.erase(last, prepear_molecules.end());
    std::swap(prepear_molecules, clear_molecules);
}




class FileNotFoundError: public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};
class BrokenFileError: public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};
class ValueError: public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};


template <typename T>
void convert(T& lhs, const std::string& s) { lhs = T(s); }

template <>
void convert<int>(int& lhs, const std::string& s) { lhs = std::stoi(s); }

template <typename T>
void input_data(T& value, const std::string& out_message,
                std::function<std::string(const T&)> validator) {
    std::string line;
    std::cout << out_message;
    while (std::getline(std::cin, line)) {
        try {
            T parsed{};
            convert(parsed, line);
            std::string err = validator(parsed);
            if (!err.empty()) throw ValueError(err);
            value = parsed;
            break;
        } catch (const ValueError& e) {
            std::cout << e.what() << '\n';
        } catch (...) {
            std::cout << "Некорректное значение" << '\n';
        }
        std::cout << out_message;
    }
}
int main()
{
    std::setlocale(LC_ALL, "");

    try
    {
        if (!std::filesystem::exists("./page_base.html")){
            throw FileNotFoundError("Файл page_base.html не обнаруженен");
        }
        if (compute_hash("./page_base.html") != -937220196862018935) {
            throw BrokenFileError("Файл page_base.html был изменен или поврежден");
        }

        std::filesystem::create_directories("pages");
        if (!std::filesystem::exists("./pages")){
            throw FileNotFoundError("не удалось создать папку");
        }
        int n, m;
        input_data<int>(n, "Количество углеродов: ", [](const int& v) -> std::string {
            if (v < 2 || v > 16 ) return "Введенное значение должно быть целым числом от 2 до 16";
            return {};
        });

        input_data<int>(m, "Количество используемых потоков: ", [](const int& v) -> std::string {
            if (v < 1)    return "Количество потоков не может быть меньше одного";
            if (v > 1000) return "Многовато";
            return {};
        });

        Molecule_container container(n, m);

        std::wcout.flush();
        std::system("pause");
    }
    catch (const std::exception& e)
    {
        std::cout << "\nОшибка: " << e.what() << "\n";
    }
    return 0;
}