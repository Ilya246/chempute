#include <iostream>
#include <fstream>
#include <filesystem>
#include <numeric>
#include <string>
#include <string_view>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <cmath>
#include <algorithm>
#include <iomanip>

namespace fs = std::filesystem;

// get minimum number to multiply this by to get an integer
long long get_min_multiply(double val) {
    long long denom = 1;
    while (std::abs(std::round(val) - val) > val * 1e-6) {
        val *= 10;
        denom *= 10;
    }
    return denom / std::gcd((long long)std::round(val), denom);
}

struct Recipe {
    struct Ingredient {
        std::string name;
        double amount;
        bool is_catalyst;
    };

    std::string id;
    std::vector<Ingredient> inputs;
    std::unordered_map<std::string, double> outputs;
};

class Chempute {
public:
    Chempute(std::string root_path, std::string ignore_file)
        : root_path_(std::move(root_path)), ignore_file_(std::move(ignore_file)) {}

    void run() {
        loadIgnores();
        if (!fs::exists(root_path_)) {
            std::cerr << "Error: Directory '" << root_path_ << "' does not exist.\n";
            return;
        }

        std::cout << "Parsing recipes from '" << root_path_ << "'...\n";
        for (const auto& entry : fs::recursive_directory_iterator(root_path_)) {
            if (entry.is_regular_file()) {
                std::string ext = entry.path().extension().string();
                if (ext == ".yml" || ext == ".yaml") {
                    parseFile(entry.path());
                }
            }
        }

        std::cout << "Loaded " << all_recipes_.size() << " recipes.\n";

        std::vector<std::string> sorted_reagents;
        for (const auto& pair : reagent_recipesid_map_) {
            sorted_reagents.push_back(pair.first);
        }
        std::sort(sorted_reagents.begin(), sorted_reagents.end());

        std::ofstream outfile("recipes_output.txt");
        if (!outfile) {
            std::cerr << "Error: Could not open recipes_output.txt\n";
            return;
        }

        for (const auto& name : sorted_reagents) {
            if (ignored_reagents_.contains(name)) continue;
            outfile << "\n[R] " << name << "\n";
            std::cout << "doing recipe for " << name << std::endl;
            long long batches = getMinBatch(name, {});
            writeRecipeTree(outfile, name, 0, batches, {}, true);
        }
        std::cout << "Done.\n";
    }

private:
    std::string root_path_;
    std::string ignore_file_;
    std::unordered_set<std::string> ignored_reagents_;
    std::vector<Recipe> all_recipes_;
    std::unordered_map<std::string, std::vector<size_t>> reagent_recipesid_map_;
    std::unordered_map<std::string, long long> min_batch_cache_;


    long long getMinBatch(const std::string& reagent, std::unordered_set<std::string> visited) {
        // std::cout << "  getting batch scale for " << reagent << std::endl;
        if (ignored_reagents_.contains(reagent)) return 1;
        if (min_batch_cache_.contains(reagent)) return min_batch_cache_[reagent];

        // If no recipes, it's a base reagent, 1 batch is fine (atomic unit).
        auto it = reagent_recipesid_map_.find(reagent);
        if (it == reagent_recipesid_map_.end()) return 1;

        if (visited.count(reagent)) return 1; // Cycle break
        visited.insert(reagent);

        long long global_lcm = 1;

        bool memorise = true;
        // For every way to make this reagent...
        for (size_t recipe_idx : it->second) {
            const Recipe& r = all_recipes_[recipe_idx];

            // Calculate the LCM required for THIS recipe's inputs
            long long current_recipe_mult = 1;
            long long current_recipe_gcd = -1;

            for (const auto& input : r.inputs) {
                if (input.name != reagent && visited.count(input.name)) memorise = false;
                long long base_get_amount = getMinBatch(input.name, visited);
                long long req_multiply = get_min_multiply(input.amount);
                long long base_req_amount = input.amount * req_multiply;
                long long actual_amount = std::lcm(base_req_amount, base_get_amount);
                long long get_batches = actual_amount / base_get_amount;
                long long req_batches = req_multiply * actual_amount / base_req_amount;
                long long input_gcd = std::gcd(get_batches, actual_amount);
                long long input_req_lcm = req_batches;
                current_recipe_mult = std::lcm(current_recipe_mult, input_req_lcm);
                current_recipe_gcd = current_recipe_gcd == -1 ? input_gcd : std::gcd(current_recipe_gcd, input_gcd);
                // printf("    r %s req %s, bga %lli, rm %lli, bra %lli, aa %lli, gb %lli, rb %lli, ig %lli, irl %lli, crm %lli, crg %lli\n", reagent.c_str(), input.name.c_str(), base_get_amount, req_multiply, base_req_amount, actual_amount, get_batches, req_batches, input_gcd, input_req_lcm, current_recipe_mult, current_recipe_gcd);
            }
            double cur_out = r.outputs.at(reagent);
            current_recipe_gcd = std::gcd(current_recipe_gcd, (long long)(cur_out * get_min_multiply(cur_out)));
            double out_scaled = cur_out * current_recipe_mult;
            out_scaled *= get_min_multiply(out_scaled);
            current_recipe_mult = std::round(out_scaled) / (current_recipe_gcd == -1 ? 1 : current_recipe_gcd);

            // Aggregate this recipe's requirement into the global requirement for the reagent
            global_lcm = std::lcm(global_lcm, current_recipe_mult);
        }

        if (memorise) min_batch_cache_[reagent] = global_lcm;
        // std::cout << "    [!]" + reagent + " got lcm " << global_lcm << std::endl;
        return global_lcm;
    }

    // write this recipe to output file
    void writeRecipeTree(std::ostream& out, const std::string& name,
                         int indent_level, double parent_mult_batches,
                         std::unordered_set<std::string> traversed,
                         bool write_totals = false) {

        std::string indent(indent_level * 3, ' ');

        if (traversed.count(name)) {
            out << indent << "[LOOP] " << name << "\n";
            return;
        }
        traversed.insert(name);

        // check if we have recipes that make us
        auto it = reagent_recipesid_map_.find(name);

        if (it == reagent_recipesid_map_.end()) {
            out << indent << "[B] " << name;
            if (parent_mult_batches > 0) out << ": " << formatNum(parent_mult_batches);
            out << "\n";
            return;
        }

        const auto& indices = it->second;
        bool first = true;

        for (size_t idx : indices) {
            const Recipe& r = all_recipes_[idx];
            if (!first) out << indent << "[OR]\n";
            first = false;

            double yield = r.outputs.at(name);
            double current_scale = parent_mult_batches / yield;

            // Outputs
            for (const auto& [out_name, amt] : r.outputs) {
                out << indent << "[O] " << out_name << ": " << formatNum(amt * current_scale) << "\n";
            }

            // Inputs
            for (const auto& in : r.inputs) {
                double needed = in.amount * current_scale;
                char type = 'I';
                if (in.is_catalyst) {
                    needed = in.amount;
                    type = 'C';
                }
                out << indent << "[" << type << "] " << in.name << ": " << formatNum(needed) << "\n";

                if (!ignored_reagents_.contains(in.name)) writeRecipeTree(out, in.name, indent_level + 1, needed, traversed);
            }
        }
    }

    // load ignores (chempute_ignore.txt by default)
    // any ignored reagents will be treated as having no recipes
    void loadIgnores() {
        if (!fs::exists(ignore_file_)) return;
        std::ifstream file(ignore_file_);
        std::string line;
        while (std::getline(file, line)) {
            line.erase(0, line.find_first_not_of(" \t\r\n"));
            line.erase(line.find_last_not_of(" \t\r\n") + 1);
            if (!line.empty()) ignored_reagents_.insert(line);
        }
    }

    // parse file for reactions
    // very crude yml parser that parses what it needs to parse
    void parseFile(const fs::path& path) {
        std::ifstream file(path);
        std::string line_buffer;

        Recipe current_recipe;
        bool in_recipe = false;
        std::string current_context_key;

        enum State { NONE, REACTANTS, PRODUCTS, EFFECTS };
        State state = NONE;

        while (std::getline(file, line_buffer)) {
            std::string_view line(line_buffer);

            size_t comment_pos = line.find('#');
            if (comment_pos != std::string_view::npos) line = line.substr(0, comment_pos);

            size_t indent = 0;
            while (indent < line.size() && line[indent] == ' ') indent++;

            while (!line.empty() && std::isspace(line.front())) line.remove_prefix(1);
            while (!line.empty() && std::isspace(line.back())) line.remove_suffix(1);
            if (line.empty()) continue;

            std::string_view key = line;
            std::string_view val = "";
            size_t colon = line.find(':');

            if (colon != std::string_view::npos) {
                key = line.substr(0, colon);
                val = line.substr(colon + 1);
                // Trim key/val
                while (!key.empty() && std::isspace(key.back())) key.remove_suffix(1);
                while (!val.empty() && std::isspace(val.front())) val.remove_prefix(1);
            }

            if (indent == 0 || indent == 2) {
                if (key == "- type" && val == "reaction") {
                    if (in_recipe) saveRecipe(current_recipe);
                    current_recipe = Recipe();
                    in_recipe = true;
                    state = NONE;
                }
                else if (in_recipe) {
                    if (key == "id") current_recipe.id = std::string(val);
                    else if (key == "reactants") state = REACTANTS;
                    else if (key == "products") state = PRODUCTS;
                    else if (key == "effects") state = EFFECTS;
                    else state = NONE;
                }
            }
            else if (indent == 4 && in_recipe) {
                if (state == REACTANTS) {
                    current_context_key = std::string(key);
                    double amt = val.empty() ? 0.0 : view_stod(val);
                    current_recipe.inputs.push_back({current_context_key, amt, false});
                } else if (state == PRODUCTS) {
                    if (!val.empty()) current_recipe.outputs[std::string(key)] = view_stod(val);
                }
            }
            else if ((indent == 5 || indent == 6) && in_recipe) {
                if (state == REACTANTS && !current_recipe.inputs.empty() && current_recipe.inputs.back().name == current_context_key) {
                    if (key == "amount") current_recipe.inputs.back().amount = view_stod(val);
                    else if (key == "catalyst") current_recipe.inputs.back().is_catalyst = (val == "true");
                } else if (state == EFFECTS && key == "entity") {
                    current_recipe.outputs[std::string(val)] = 1.0;
                }
            }
        }
        if (in_recipe) saveRecipe(current_recipe);
    }

    // memorises a recipe
    void saveRecipe(const Recipe& r) {
        if (r.id.empty() || (r.outputs.empty() && r.inputs.empty())) return;
        all_recipes_.push_back(r);
        size_t idx = all_recipes_.size() - 1;
        for (const auto& [name, _] : r.outputs) {
            reagent_recipesid_map_[name].push_back(idx);
        }
    }

    // std::stod() for string_view
    double view_stod(std::string_view sv) {
        return std::stod(std::string(sv));
    }

    // nice human-readable number formatting
    std::string formatNum(double d) {
        if (std::abs(d - std::round(d)) < 0.001)
            return std::to_string(static_cast<long long>(std::round(d)));
        std::stringstream ss;
        ss << std::fixed << std::setprecision(2) << d;
        std::string s = ss.str();
        s.erase(s.find_last_not_of('0') + 1, std::string::npos);
        if (s.back() == '.') s.pop_back();
        return s;
    }
};

int main(int argc, char* argv[]) {
    std::ios_base::sync_with_stdio(false);
    std::string path = "Reactions";
    std::string ignore = "chempute_ignore.txt";
    std::cout << "gmm 0.3: " << get_min_multiply(0.3) << std::endl;
    std::cout << "gmm 0.32: " << get_min_multiply(0.32) << std::endl;
    std::cout << "gmm 0.323: " << get_min_multiply(0.323) << std::endl;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "-p" && i + 1 < argc) path = argv[++i];
        else if (arg == "-i" && i + 1 < argc) ignore = argv[++i];
    }

    Chempute app(path, ignore);
    app.run();

    return 0;
}
