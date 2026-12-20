#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

const double INF = numeric_limits<double>::infinity();
const double ALPHA = 1.0;          // importance of travel time
const double BETA = 1.5;           // importance of safety risk
const double ACTIVITY_CAP = 20.0;  // activity at which a road counts as fully "active"
const double ROAD_FACTOR = 1.3;    // real road length is about 1.3x straight-line distance
const double MAIN_SPEED_KMPH = 35.0;
const double MINOR_SPEED_KMPH = 25.0;

// 1. GRAPH and 2. WEIGHTED GRAPH

struct Location {            // a vertex
    string name;
    double lat, lon;
    bool isHospital;
};

struct Road {                // an edge (stored once per direction)
    int to;
    string name;
    double lengthKm;
    double timeMin;          // T
    bool isMain;             // main road or side road
    int openShops;           // shops / food / fuel open at night along this road
    int hospitals;           // hospitals / pharmacies along this road
};

class Graph {
public:
    vector<Location> vertices;
    vector<vector<Road>> adj;    // adjacency list: adj[u] = roads leaving u

    int addLocation(const string& name, double lat, double lon, bool hospital = false) {
        vertices.push_back({name, lat, lon, hospital});
        adj.push_back({});
        return (int)vertices.size() - 1;
    }

    // Undirected road: add u->v and v->u. Length and time are computed from coordinates.
    void addRoad(int u, int v, const string& name, bool isMain, int shops, int hospitals) {
        double km = haversineKm(vertices[u], vertices[v]) * ROAD_FACTOR;
        double minutes = km / (isMain ? MAIN_SPEED_KMPH : MINOR_SPEED_KMPH) * 60.0;
        adj[u].push_back({v, name, km, minutes, isMain, shops, hospitals});
        adj[v].push_back({u, name, km, minutes, isMain, shops, hospitals});
    }

    int vertexCount() const { return (int)vertices.size(); }
    int edgeCount() const {
        int e = 0;
        for (const auto& list : adj) e += (int)list.size();
        return e / 2;  // each road stored twice
    }

    static double haversineKm(const Location& a, const Location& b) {
        const double R = 6371.0, D = 3.14159265358979323846 / 180.0;
        double dLat = (b.lat - a.lat) * D, dLon = (b.lon - a.lon) * D;
        double h = sin(dLat / 2) * sin(dLat / 2) +
                   cos(a.lat * D) * cos(b.lat * D) * sin(dLon / 2) * sin(dLon / 2);
        return 2 * R * asin(sqrt(h));
    }
};

// Safety risk of one road: 0 = low risk (busy main road), 1 = high risk (quiet lane)
double roadRisk(const Road& r) {
    double activity = r.openShops + 3.0 * r.hospitals;
    double activityNorm = min(activity, ACTIVITY_CAP) / ACTIVITY_CAP;
    return 1.0 - (0.5 * (r.isMain ? 1.0 : 0.0) + 0.5 * activityNorm);
}

// Two weight functions on the SAME graph
double costFastest(const Road& r) { return r.timeMin; }                     // C = T
double costSafer(const Road& r) {                                           // C = aT + bR
    double R = r.timeMin * roadRisk(r);  // risk measured in "risky minutes"
    return ALPHA * r.timeMin + BETA * R;
}

// 5. PRIORITY QUEUE (binary min-heap, written from scratch)

struct HeapItem {
    double priority;   // distance from source
    int vertex;
};

class MinHeap {
    vector<HeapItem> heap;  // parent(i) = (i-1)/2, children = 2i+1, 2i+2

    void siftUp(int i) {
        while (i > 0) {
            int parent = (i - 1) / 2;
            if (heap[parent].priority <= heap[i].priority) break;
            swap(heap[parent], heap[i]);
            i = parent;
        }
    }
    void siftDown(int i) {
        int n = (int)heap.size();
        while (true) {
            int left = 2 * i + 1, right = 2 * i + 2, smallest = i;
            if (left < n && heap[left].priority < heap[smallest].priority) smallest = left;
            if (right < n && heap[right].priority < heap[smallest].priority) smallest = right;
            if (smallest == i) break;
            swap(heap[smallest], heap[i]);
            i = smallest;
        }
    }

public:
    bool empty() const { return heap.empty(); }

    void push(double priority, int vertex) {        // O(log n)
        heap.push_back({priority, vertex});
        siftUp((int)heap.size() - 1);
    }

    HeapItem pop() {                                // O(log n): remove the minimum
        HeapItem top = heap[0];
        heap[0] = heap.back();
        heap.pop_back();
        if (!heap.empty()) siftDown(0);
        return top;
    }
};

// 3. DIJKSTRA'S ALGORITHM  and  4. GREEDY STRATEGY

struct StepLog {
    int vertex;
    double dist;
};

struct RouteResult {
    bool found = false;
    double cost = INF;
    vector<int> path;           // vertices from source to target
    vector<Road> roads;         // roads used, in order
    int greedySteps = 0;        // number of vertices settled
    vector<StepLog> settleOrder;
};

RouteResult dijkstra(const Graph& g, int source, int target, double (*weight)(const Road&)) {
    int n = g.vertexCount();
    vector<double> dist(n, INF);
    vector<int> prev(n, -1);
    vector<int> prevRoad(n, -1);   // index of road in adj[prev[v]]
    vector<bool> settled(n, false);
    MinHeap pq;
    RouteResult res;

    dist[source] = 0.0;
    pq.push(0.0, source);

    while (!pq.empty()) {
        HeapItem item = pq.pop();          // GREEDY CHOICE: cheapest unsettled vertex
        int u = item.vertex;
        if (settled[u]) continue;          // stale entry (lazy deletion)
        settled[u] = true;                 // distance of u is now final
        res.greedySteps++;
        res.settleOrder.push_back({u, item.priority});
        if (u == target) break;

        for (int i = 0; i < (int)g.adj[u].size(); i++) {
            const Road& r = g.adj[u][i];
            double nd = dist[u] + weight(r);
            if (nd < dist[r.to]) {          // RELAXATION
                dist[r.to] = nd;
                prev[r.to] = u;
                prevRoad[r.to] = i;
                pq.push(nd, r.to);
            }
        }
    }

    if (!settled[target]) return res;

    res.found = true;
    res.cost = dist[target];
    for (int v = target; v != -1; v = prev[v]) res.path.insert(res.path.begin(), v);
    for (size_t k = 1; k < res.path.size(); k++) {
        int v = res.path[k];
        res.roads.push_back(g.adj[prev[v]][prevRoad[v]]);
    }
    return res;
}

// Route summary and Safety Score

struct Summary {
    double km = 0, minutes = 0, mainPct = 0;
    int shops = 0, hospitals = 0, score = 0;
    string label;
};

Summary summarise(const RouteResult& r) {
    Summary s;
    double mainKm = 0;
    for (const Road& road : r.roads) {
        s.km += road.lengthKm;
        s.minutes += road.timeMin;
        if (road.isMain) mainKm += road.lengthKm;
        s.shops += road.openShops;
        s.hospitals += road.hospitals;
    }
    s.mainPct = s.km > 0 ? 100.0 * mainKm / s.km : 0;
    // Safety Score /100 = 40% main roads + 40% open shops per km (10/km = full)
    //                   + 20% hospitals and pharmacies (3 or more = full)
    double shopsPerKm = s.km > 0 ? s.shops / s.km : 0;
    double score = 0.4 * s.mainPct + 0.4 * min(shopsPerKm, 10.0) / 10.0 * 100.0 +
                   0.2 * min((double)s.hospitals, 3.0) / 3.0 * 100.0;
    s.score = (int)lround(score);
    s.label = s.score >= 70 ? "Good" : (s.score >= 40 ? "Moderate" : "Low");
    return s;
}

// Coimbatore road network (sample data)

Graph buildCoimbatore() {
    Graph g;
    int gandhipuram = g.addLocation("Gandhipuram Bus Stand", 11.0175, 76.9660);
    int junction    = g.addLocation("Coimbatore Railway Junction", 10.9965, 76.9670);
    int townHall    = g.addLocation("Town Hall", 10.9945, 76.9614);
    int ukkadam     = g.addLocation("Ukkadam Bus Stand", 10.9878, 76.9612);
    int rsPuram     = g.addLocation("R.S. Puram", 11.0085, 76.9505);
    int saibaba     = g.addLocation("Saibaba Colony", 11.0240, 76.9460);
    int brookefields= g.addLocation("Brookefields Mall", 11.0090, 76.9600);
    int raceCourse  = g.addLocation("Race Course", 11.0010, 76.9780);
    int cmch        = g.addLocation("Govt. Medical College Hospital", 10.9945, 76.9705, true);
    int sungam      = g.addLocation("Sungam", 10.9975, 76.9810);
    int ramanathapuram = g.addLocation("Ramanathapuram", 10.9960, 76.9950);
    int singanallur = g.addLocation("Singanallur", 10.9995, 77.0320);
    int lakshmiMills= g.addLocation("Lakshmi Mills Junction", 11.0070, 76.9890);
    int peelamedu   = g.addLocation("Peelamedu", 11.0250, 77.0030);
    int psgHospital = g.addLocation("PSG Hospitals", 11.0233, 77.0105, true);
    int hopeCollege = g.addLocation("Hope College", 11.0300, 77.0170);
    int kmch        = g.addLocation("KMCH Hospital", 11.0440, 77.0400, true);
    int airport     = g.addLocation("Coimbatore Airport", 11.0300, 77.0434);
    int ganapathy   = g.addLocation("Ganapathy", 11.0370, 76.9750);
    int saravanampatti = g.addLocation("Saravanampatti", 11.0780, 77.0000);
    int thudiyalur  = g.addLocation("Thudiyalur", 11.0790, 76.9420);
    int kavundampalayam = g.addLocation("Kavundampalayam", 11.0480, 76.9500);
    int vadavalli   = g.addLocation("Vadavalli", 11.0250, 76.9020);
    int kuniyamuthur= g.addLocation("Kuniyamuthur", 10.9600, 76.9500);
    int podanur     = g.addLocation("Podanur", 10.9580, 76.9800);
    int avarampalayam = g.addLocation("Avarampalayam", 11.0300, 76.9930);
    int tidelPark   = g.addLocation("Tidel Park", 11.0280, 77.0260);
    int puliakulam  = g.addLocation("Puliakulam", 11.0020, 76.9930);

    //            from          to             road name                 main  shops hosp
    g.addRoad(gandhipuram, brookefields, "100 Feet Road",              true,  22, 1);
    g.addRoad(gandhipuram, junction,     "Dr. Nanjappa Road",          true,  25, 1);
    g.addRoad(gandhipuram, ganapathy,    "Sathy Road",                 true,  15, 1);
    g.addRoad(gandhipuram, lakshmiMills, "Avinashi Road",              true,  18, 1);
    g.addRoad(gandhipuram, avarampalayam,"Avarampalayam Road",         false,  4, 0);
    g.addRoad(brookefields, rsPuram,     "D.B. Road",                  true,  16, 1);
    g.addRoad(rsPuram, saibaba,          "N.S.R. Road",                false,  5, 0);
    g.addRoad(rsPuram, townHall,         "Raja Street",                false,  6, 0);
    g.addRoad(rsPuram, vadavalli,        "Thadagam Road",              false,  3, 0);
    g.addRoad(saibaba, kavundampalayam,  "Mettupalayam Road",          true,  12, 1);
    g.addRoad(kavundampalayam, thudiyalur,"Mettupalayam Road",         true,  10, 1);
    g.addRoad(saibaba, vadavalli,        "Maruthamalai Road",          true,   8, 1);
    g.addRoad(kavundampalayam, ganapathy,"G.N. Mills Road",            false,  3, 0);
    g.addRoad(townHall, ukkadam,         "Oppanakara Street",          true,  14, 0);
    g.addRoad(townHall, junction,        "State Bank Road",            true,  12, 0);
    g.addRoad(junction, cmch,            "Trichy Road",                true,  20, 2);
    g.addRoad(cmch, sungam,              "Trichy Road",                true,  14, 2);
    g.addRoad(sungam, ramanathapuram,    "Trichy Road",                true,  16, 1);
    g.addRoad(ramanathapuram, singanallur,"Trichy Road",               true,  12, 1);
    g.addRoad(sungam, raceCourse,        "Race Course Road",           false,  4, 0);
    g.addRoad(raceCourse, junction,      "Arts College Road",          false,  5, 0);
    g.addRoad(raceCourse, lakshmiMills,  "West Club Road",             false,  2, 0);
    g.addRoad(lakshmiMills, puliakulam,  "Puliakulam Road",            false,  6, 0);
    g.addRoad(puliakulam, ramanathapuram,"Puliakulam - Ramanathapuram Road", false, 5, 1);
    g.addRoad(lakshmiMills, peelamedu,   "Avinashi Road",              true,  15, 1);
    g.addRoad(peelamedu, psgHospital,    "Avinashi Road",              true,  12, 2);
    g.addRoad(psgHospital, hopeCollege,  "Avinashi Road",              true,  14, 1);
    g.addRoad(hopeCollege, airport,      "Avinashi Road",              true,  10, 0);
    g.addRoad(airport, kmch,             "Avinashi Road",              true,   9, 2);
    g.addRoad(hopeCollege, tidelPark,    "Vilankurichi Road",          false,  3, 0);
    g.addRoad(tidelPark, saravanampatti, "Vilankurichi - Saravanampatti Road", false, 2, 0);
    g.addRoad(hopeCollege, singanallur,  "Kamarajar Road",             true,   9, 1);
    g.addRoad(ganapathy, saravanampatti, "Sathy Road",                 true,  11, 1);
    g.addRoad(ganapathy, avarampalayam,  "Ganapathy - Avarampalayam Road", false, 3, 0);
    g.addRoad(avarampalayam, peelamedu,  "Avarampalayam - Peelamedu Road", false, 4, 0);
    g.addRoad(thudiyalur, saravanampatti,"Thudiyalur - Saravanampatti Road", false, 2, 0);
    g.addRoad(ukkadam, kuniyamuthur,     "Palakkad Road",              true,  10, 1);
    g.addRoad(ukkadam, podanur,          "Podanur Road",               false,  4, 0);
    g.addRoad(podanur, ramanathapuram,   "Podanur - Ramanathapuram Road", false, 3, 0);
    return g;
}


// Map output (Leaflet + OpenStreetMap, dark night style)

string jsEscape(const string& s) {
    string out;
    for (char c : s) {
        if (c == '\\' || c == '\'' || c == '"') out += '\\';
        out += c;
    }
    return out;
}

string coordsJs(const Graph& g, const vector<int>& path) {
    ostringstream os;
    os << fixed << setprecision(6) << "[";
    for (size_t i = 0; i < path.size(); i++) {
        if (i) os << ",";
        os << "[" << g.vertices[path[i]].lat << "," << g.vertices[path[i]].lon << "]";
    }
    os << "]";
    return os.str();
}

string tooltipText(const string& title, const Summary& s) {
    ostringstream os;
    os << fixed << setprecision(1) << "<b>" << title << "</b><br>Safety Score: " << s.score << "/100 ("
       << s.label << ")<br>" << s.minutes << " min, " << s.km << " km, " << (int)lround(s.mainPct)
       << "% main roads";
    return jsEscape(os.str());
}

void writeMap(const Graph& g, const RouteResult& fast, const RouteResult& safe,
              const Summary& fs, const Summary& ss, const string& file) {
    const bool samePath = (fast.path == safe.path);
    ofstream out(file);
    out << fixed << setprecision(6);
    // R"HTML( ... )HTML" is a raw string with a custom end marker, so ")" inside is safe.
    out << R"HTML(<!doctype html>
<html><head><meta charset="utf-8"><title>NightWise - Coimbatore</title>
<meta name="viewport" content="width=device-width, initial-scale=1">
<link rel="stylesheet" href="https://unpkg.com/leaflet@1.9.4/dist/leaflet.css">
<style>
  html, body, #map { margin: 0; height: 100%; background: #f3ece0; font-family: Segoe UI, Arial, sans-serif; }
  .legend { background: rgba(247,241,229,0.95); color: #1d3557; border: 1px solid #d8cdb8; border-radius: 8px;
            padding: 8px 10px; font-size: 12px; line-height: 1.7; }
  .legend i { display: inline-block; width: 22px; height: 5px; border-radius: 3px; margin-right: 6px; vertical-align: middle; }
  .leaflet-tooltip { font-size: 12px; }
</style></head><body>
<div id="map"></div>
<script src="https://unpkg.com/leaflet@1.9.4/dist/leaflet.js"></script>
<script>
const map = L.map('map', {zoomControl: false});
L.control.zoom({position: 'bottomright'}).addTo(map);

// Map tiles that need no API key and work when this file is opened from disk.
// If one provider fails, the next one is tried.
const providers = [
  ['https://server.arcgisonline.com/ArcGIS/rest/services/World_Street_Map/MapServer/tile/{z}/{y}/{x}',
   'Tiles &copy; Esri &mdash; Esri, HERE, Garmin, OpenStreetMap contributors'],
  ['https://server.arcgisonline.com/ArcGIS/rest/services/World_Topo_Map/MapServer/tile/{z}/{y}/{x}',
   'Tiles &copy; Esri &mdash; Esri, HERE, Garmin, OpenStreetMap contributors'],
  ['https://tile.openstreetmap.org/{z}/{x}/{y}.png', '&copy; OpenStreetMap contributors']
];
let current = null, index = 0, errors = 0;
function useProvider(i) {
  if (current) map.removeLayer(current);
  errors = 0;
  current = L.tileLayer(providers[i][0], {maxZoom: 19, attribution: providers[i][1]}).addTo(map);
  current.on('tileerror', () => {
    errors++;
    if (errors >= 3 && index < providers.length - 1) useProvider(++index);
  });
}
useProvider(0);
)HTML";

    // all roads (edges) as thin grey lines
    out << "const roads = [";
    bool first = true;
    for (int u = 0; u < g.vertexCount(); u++)
        for (const Road& r : g.adj[u])
            if (u < r.to) {
                if (!first) out << ",";
                first = false;
                out << "[[" << g.vertices[u].lat << "," << g.vertices[u].lon << "],["
                    << g.vertices[r.to].lat << "," << g.vertices[r.to].lon << "],'"
                    << jsEscape(r.name) << "'," << (r.isMain ? "true" : "false") << "]";
            }
    out << "];\n";
    out << "roads.forEach(r => L.polyline([r[0], r[1]], {color: '#8a9bb0', weight: r[3] ? 3 : 2, "
           "opacity: 0.7}).bindTooltip(r[2] + (r[3] ? ' (main road)' : '')).addTo(map));\n";

    // all locations (vertices)
    out << "const places = [";
    for (int v = 0; v < g.vertexCount(); v++) {
        if (v) out << ",";
        out << "['" << jsEscape(g.vertices[v].name) << "'," << g.vertices[v].lat << ","
            << g.vertices[v].lon << "," << (g.vertices[v].isHospital ? "true" : "false") << "]";
    }
    out << "];\n";
    out << "places.forEach(p => L.circleMarker([p[1], p[2]], {radius: p[3] ? 7 : 5, color: '#1d3557', "
           "weight: 1.5, fillColor: p[3] ? '#e63946' : '#f7f1e5', fillOpacity: 0.95})"
           ".bindTooltip(p[0]).addTo(map));\n";

    // the two routes: SAFER = green, FASTEST = blue
    out << "const SAFE_COLOR = '#2e9e4f', FAST_COLOR = '#1f6fd1';\n";
    out << "const samePath = " << (samePath ? "true" : "false") << ";\n";
    out << "const fast = " << coordsJs(g, fast.path) << ";\n";
    out << "const safe = " << coordsJs(g, safe.path) << ";\n";
    out << "const fastTip = '" << tooltipText("Fastest Route (C = T)", fs) << "';\n";
    out << "const safeTip = '" << tooltipText("NightWise Safer Route (C = aT + bR)", ss) << "';\n";
    out << R"HTML(if (samePath) {
  L.polyline(safe, {color: '#ffffff', weight: 11, opacity: 0.9}).addTo(map);
  L.polyline(safe, {color: SAFE_COLOR, weight: 7})
    .bindTooltip(safeTip + '<br><i>Same as the fastest route</i>', {sticky: true}).addTo(map);
} else {
  // fastest drawn wide underneath, safer drawn on top: shared roads show a green
  // line with blue edges, so each route keeps its own colour.
  L.polyline(fast, {color: '#ffffff', weight: 13, opacity: 0.9}).addTo(map);
  L.polyline(safe, {color: '#ffffff', weight: 13, opacity: 0.9}).addTo(map);
  L.polyline(fast, {color: FAST_COLOR, weight: 10}).bindTooltip(fastTip, {sticky: true}).addTo(map);
  L.polyline(safe, {color: SAFE_COLOR, weight: 5}).bindTooltip(safeTip, {sticky: true}).addTo(map);
}

const legend = L.control({position: 'topright'});
legend.onAdd = () => {
  const d = L.DomUtil.create('div', 'legend');
  d.innerHTML = '<div><i style="background:' + SAFE_COLOR + '"></i>NightWise Safer Route</div>' +
                (samePath ? '<div><i style="background:' + FAST_COLOR + '"></i>Fastest Route (same as safer)</div>'
                          : '<div><i style="background:' + FAST_COLOR + '"></i>Fastest Route</div>') +
                '<div><i style="background:#e63946;height:10px;width:10px;border-radius:50%"></i>Hospital</div>';
  return d;
};
legend.addTo(map);

function pin(ll, text) {
  L.marker(ll, {icon: L.divIcon({className: '', iconSize: [30, 30], iconAnchor: [15, 15],
    html: '<div style="width:30px;height:30px;border-radius:50%;background:#1d3557;border:3px solid #ffffff;' +
          'display:grid;place-items:center;font-weight:700;color:#ffffff;box-shadow:0 2px 6px #1d355766">' +
          text + '</div>'})}).addTo(map);
}
pin(safe[0], 'A');
pin(safe[safe.length - 1], 'B');
map.fitBounds(L.latLngBounds(fast.concat(safe)).pad(0.25));
</script></body></html>
)HTML";
}

void openInBrowser(const string& file) {
#ifdef _WIN32
    string cmd = "start \"\" \"" + file + "\"";
#elif __APPLE__
    string cmd = "open \"" + file + "\"";
#else
    string cmd = "xdg-open \"" + file + "\" >/dev/null 2>&1 &";
#endif
    if (system(cmd.c_str()) != 0)
        cout << "Open " << file << " in your browser to see the map.\n";
}

// Path decoding: turn the vertex path from Dijkstra into named directions

struct Leg {
    string road;
    double km;
    double minutes;
    vector<int> via;   // locations passed without changing road
    int to;            // location where this road ends
};

vector<Leg> decodePath(const RouteResult& r) {
    vector<Leg> legs;
    for (size_t k = 0; k < r.roads.size(); k++) {
        const Road& road = r.roads[k];
        int arrive = r.path[k + 1];
        if (!legs.empty() && legs.back().road == road.name) {   // same road continues
            legs.back().via.push_back(legs.back().to);
            legs.back().to = arrive;
            legs.back().km += road.lengthKm;
            legs.back().minutes += road.timeMin;
        } else {
            legs.push_back({road.name, road.lengthKm, road.timeMin, {}, arrive});
        }
    }
    return legs;
}

// Console output

namespace ui {
const string RESET = "\033[0m", BOLD = "\033[1m", DIM = "\033[90m";
const string GREEN = "\033[32m", BLUE = "\033[94m", YELLOW = "\033[33m", RED = "\033[31m", CYAN = "\033[36m";
const string LINE = "  ────────────────────────────────────────────────────────────────";

void setup() {
#ifdef _WIN32
    system("chcp 65001 > nul");   // UTF-8 output; also enables colour codes in the console
#endif
}

void clear() { cout << "\033[2J\033[3J\033[H" << flush; }

void header() {
    cout << "\n" << CYAN << BOLD
         << "  ╔══════════════════════════════════════════════════════════════╗\n"
         << "  ║   N I G H T W I S E                                          ║\n"
         << "  ╚══════════════════════════════════════════════════════════════╝" << RESET << "\n"
         << "    Night-Time Safety Route Finder  ·  Coimbatore\n"
         << DIM << "    Choose Your Route. Travel Informed." << RESET << "\n\n";
}

string fmt(double x, int prec) {
    ostringstream os;
    os << fixed << setprecision(prec) << x;
    return os.str();
}

string padRight(const string& plain, size_t width) {
    return plain.size() >= width ? plain : plain + string(width - plain.size(), ' ');
}

string scoreColour(const Summary& s) {
    return s.score >= 70 ? GREEN : (s.score >= 40 ? YELLOW : RED);
}

string scoreBar(const Summary& s) {
    int filled = (int)lround(s.score / 5.0);   // 20 cells
    string bar;
    for (int i = 0; i < 20; i++) bar += (i < filled ? "█" : "░");
    return scoreColour(s) + bar + RESET;
}

void locations(const Graph& g) {
    cout << BOLD << "  LOCATIONS" << RESET << "\n" << DIM << LINE << RESET << "\n";
    int n = g.vertexCount(), half = (n + 1) / 2;
    for (int row = 0; row < half; row++) {
        for (int col = 0; col < 2; col++) {
            int i = row + col * half;
            if (i >= n) continue;
            const Location& loc = g.vertices[i];
            cout << "   " << DIM << setw(2) << i + 1 << RESET << " "
                 << (loc.isHospital ? RED + "+" + RESET : string(" ")) << " "
                 << (col == 0 ? padRight(loc.name, 32) : loc.name);
        }
        cout << "\n";
    }
    cout << DIM << LINE << RESET << "\n";
    cout << "   " << RED << "+" << RESET << DIM << " hospital" << RESET << "\n\n";
}

int askNumber(const string& label, int lo, int hi) {
    while (true) {
        cout << "  " << padRight(label, 20) << DIM << "(" << lo << "-" << hi << ")" << RESET << "  › ";
        string line;
        if (!getline(cin, line)) exit(0);
        try {
            size_t used = 0;
            int x = stoi(line, &used);
            if (line.find_first_not_of(" \t", used) == string::npos && x >= lo && x <= hi) return x;
        } catch (...) {
        }
        cout << "  " << RED << "Enter a number from " << lo << " to " << hi << "." << RESET << "\n";
    }
}

void stat(const string& label, const string& value) {
    string dots = label + " " + string(label.size() < 24 ? 24 - label.size() : 1, '.');
    cout << "     " << DIM << dots << RESET << " " << value << "\n";
}

void routeCard(const Graph& g, const string& title, const string& colour, const string& formula,
               const RouteResult& r, const Summary& s) {
    cout << "  " << colour << BOLD << "● " << title << RESET << DIM << "   cost " << formula << RESET << "\n\n";
    stat("Travel time", BOLD + fmt(s.minutes, 1) + " min" + RESET);
    stat("Distance", fmt(s.km, 1) + " km");
    stat("Main roads", to_string((int)lround(s.mainPct)) + " %");
    stat("Open shops", to_string(s.shops));
    stat("Hospitals / pharmacies", to_string(s.hospitals));
    stat("Safety Score", scoreColour(s) + BOLD + to_string(s.score) + "/100" + RESET + "  " + scoreBar(s) +
                             "  " + scoreColour(s) + s.label + RESET);

    cout << "\n     " << BOLD << "Directions" << RESET << "\n";
    vector<Leg> legs = decodePath(r);
    int step = 1;
    cout << "      " << DIM << setw(2) << step++ << RESET << "  Start at " << BOLD << g.vertices[r.path.front()].name
         << RESET << "\n";
    for (const Leg& leg : legs) {
        cout << "      " << DIM << setw(2) << step++ << RESET << "  Take " << colour << leg.road << RESET
             << " for " << fmt(leg.km, 1) << " km  →  " << g.vertices[leg.to].name;
        cout << "\n";
        if (!leg.via.empty()) {
            cout << "          " << DIM << "via ";
            for (size_t i = 0; i < leg.via.size(); i++) cout << (i ? ", " : "") << g.vertices[leg.via[i]].name;
            cout << RESET << "\n";
        }
    }
    cout << "      " << DIM << setw(2) << step << RESET << "  Arrive at " << BOLD << g.vertices[r.path.back()].name
         << RESET << "\n\n";
}
}  // namespace ui

void saveHistory(const Graph& g, int src, int dst, const Summary& fs, const Summary& ss) {
    const string file = "nightwise_history.csv";
    ifstream check(file);
    bool exists = check.good();
    check.close();
    ofstream out(file, ios::app);
    if (!exists) out << "from,to,fastest_min,fastest_score,safer_min,safer_score\n";
    out << fixed << setprecision(1) << "\"" << g.vertices[src].name << "\",\"" << g.vertices[dst].name
        << "\"," << fs.minutes << "," << fs.score << "," << ss.minutes << "," << ss.score << "\n";
}

// main

int main() {
    ui::setup();
    Graph g = buildCoimbatore();
    const int n = g.vertexCount();

    while (true) {
        ui::clear();
        ui::header();
        ui::locations(g);

        int src = ui::askNumber("Starting location", 1, n) - 1;
        int dst = ui::askNumber("Destination", 1, n) - 1;
        while (dst == src) {
            cout << "  " << ui::RED << "Start and destination are the same. Choose a different destination."
                 << ui::RESET << "\n";
            dst = ui::askNumber("Destination", 1, n) - 1;
        }

        // Same graph, two weight functions -> two runs of Dijkstra
        RouteResult fast = dijkstra(g, src, dst, costFastest);
        RouteResult safe = dijkstra(g, src, dst, costSafer);

        ui::clear();
        ui::header();
        cout << "  " << ui::BOLD << "ROUTE   " << g.vertices[src].name << "  →  " << g.vertices[dst].name
             << ui::RESET << "\n" << ui::DIM << ui::LINE << ui::RESET << "\n\n";

        if (!fast.found || !safe.found) {
            cout << "  " << ui::RED << "No road connects these locations." << ui::RESET << "\n\n";
        } else {
            Summary fs = summarise(fast), ss = summarise(safe);
            if (fast.path == safe.path) {
                ui::routeCard(g, "NIGHTWISE ROUTE  (fastest and safer agree)", ui::GREEN, "C = αT + βR", safe, ss);
            } else {
                ui::routeCard(g, "NIGHTWISE SAFER ROUTE", ui::GREEN, "C = αT + βR", safe, ss);
                ui::routeCard(g, "FASTEST ROUTE", ui::BLUE, "C = T", fast, fs);
                cout << "  " << ui::BOLD << "Comparison" << ui::RESET << "   The safer route takes "
                     << ui::BOLD << ui::fmt(ss.minutes - fs.minutes, 1) << " min longer" << ui::RESET
                     << " and scores " << ui::GREEN << ui::BOLD << (ss.score - fs.score) << " points"
                     << ui::RESET << " higher.\n\n";
            }
            const string mapFile = "nightwise_map.html";
            writeMap(g, fast, safe, fs, ss, mapFile);
            saveHistory(g, src, dst, fs, ss);
            cout << ui::DIM << ui::LINE << ui::RESET << "\n";
            cout << "  " << ui::GREEN << "✓" << ui::RESET << " Map opened in your browser  " << ui::DIM << "("
                 << mapFile << ")" << ui::RESET << "\n";
            cout << "  " << ui::GREEN << "✓" << ui::RESET << " Saved to search history  " << ui::DIM
                 << "(nightwise_history.csv)" << ui::RESET << "\n";
            openInBrowser(mapFile);
        }

        cout << "\n  " << ui::DIM << "[Enter]" << ui::RESET << " New route    " << ui::DIM << "[Q]" << ui::RESET
             << " Quit   › ";
        string ans;
        if (!getline(cin, ans) || (!ans.empty() && (ans[0] == 'q' || ans[0] == 'Q'))) break;
    }
    ui::clear();
    cout << "\n  Thank you for using NightWise. Travel safe.\n\n";
    return 0;
}
