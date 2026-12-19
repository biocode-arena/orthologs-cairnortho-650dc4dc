#include "groups.hpp"
#include "recover.hpp"

int main(int argc, char** argv) {
    try {
        if (argc != 3) throw std::runtime_error("expected output path and thread count");
        int threads = std::max(1, std::stoi(argv[2]));
        unsigned available = std::thread::hardware_concurrency();
        if (available) threads = std::min<unsigned>(threads, available);
        std::ios::sync_with_stdio(false);
        std::cin.tie(nullptr);
        auto db = read_proteins();
        Partition groups(db.proteins.size());
        vector<std::pair<std::string,int>> aliases;
        if (db.species_count >= 2) {
            IdenticalCopies copies(db);
            Chemistry chem(db);
            auto edges = search(db, chem, threads);
            combine_hits(edges, copies.links);
            vector<char> restricted;
            groups = group(db, edges, &restricted);
            auto extra = recover(db, chem, threads, groups, edges, restricted);
            if (!extra.empty()) {
                combine_hits(edges, extra);
                groups = group(db, edges);
            }
            aliases = std::move(copies.aliases);
        }
        std::ofstream out(argv[1]);
        out.exceptions(std::ios::badbit | std::ios::failbit);
        for (int i = 0; i < int(db.proteins.size()); ++i)
            out << "cg" << (groups.find(i) + 1) << '\t' << db.proteins[i].id << '\n';
        for (const auto& copy : aliases)
            out << "cg" << (groups.find(copy.second) + 1) << '\t' << copy.first << '\n';
        out.close();
    } catch (const std::exception& e) {
        std::cerr << "CairnOrtho: " << e.what() << '\n';
        return 1;
    }
}
