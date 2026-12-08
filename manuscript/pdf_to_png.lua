-- Pandoc Lua filter:
-- 1. Map .pdf figure paths to 300-DPI .png for crisp HTML/Chrome-PDF embedding.
-- 2. Prefix Figure/Table captions with "Figure S#." / "Table S#." and number sections S1..S8.
-- 3. Resolve \ref{fig:S#} / \ref{tab:S#} / \ref{sec:...} labels cleanly.

local fig_num = 0
local tab_num = 0
local sec_num = 0
local subsec_num = 0
local ref_map = {}

-- Pass 1: collect labels & assign S-numbers in document order
local function collect(doc)
  local f_i, t_i, s_i, ss_i = 0, 0, 0, 0
  doc:walk({
    Header = function(el)
      if el.level == 1 then
        s_i = s_i + 1
        ss_i = 0
        if el.identifier ~= "" then
          ref_map[el.identifier] = "S" .. tostring(s_i)
        end
      elseif el.level == 2 then
        ss_i = ss_i + 1
        if el.identifier ~= "" then
          ref_map[el.identifier] = "S" .. tostring(s_i) .. "." .. tostring(ss_i)
        end
      end
    end,
    Figure = function(el)
      f_i = f_i + 1
      if el.identifier ~= "" then
        ref_map[el.identifier] = "S" .. tostring(f_i)
      end
    end,
    Table = function(el)
      t_i = t_i + 1
      if el.identifier ~= "" then
        ref_map[el.identifier] = "S" .. tostring(t_i)
      end
    end,
  })
end

function Pandoc(doc)
  collect(doc)
  -- Pass 2: rewrite image paths, headers, captions, and internal cross-references
  return doc:walk({
    Image = function(el)
      if el.src:match("%.pdf$") then
        el.src = el.src:gsub("%.pdf$", ".png")
      end
      return el
    end,
    Header = function(el)
      if el.level == 1 and el.identifier ~= "bibliography" then
        sec_num = sec_num + 1
        subsec_num = 0
        table.insert(el.content, 1, pandoc.Space())
        table.insert(el.content, 1, pandoc.Str("S" .. tostring(sec_num) .. "."))
      elseif el.level == 2 then
        subsec_num = subsec_num + 1
        table.insert(el.content, 1, pandoc.Space())
        table.insert(el.content, 1, pandoc.Str("S" .. tostring(sec_num) .. "." .. tostring(subsec_num)))
      end
      return el
    end,
    Figure = function(el)
      fig_num = fig_num + 1
      local prefix = { pandoc.Strong({ pandoc.Str("Figure S" .. tostring(fig_num) .. ".") }), pandoc.Space() }
      if el.caption and el.caption.long and #el.caption.long > 0 then
        local first = el.caption.long[1]
        if first.t == "Plain" or first.t == "Para" then
          for i = #prefix, 1, -1 do
            table.insert(first.content, 1, prefix[i])
          end
        end
      end
      return el
    end,
    Table = function(el)
      tab_num = tab_num + 1
      local prefix = { pandoc.Strong({ pandoc.Str("Table S" .. tostring(tab_num) .. ".") }), pandoc.Space() }
      if el.caption and el.caption.long and #el.caption.long > 0 then
        local first = el.caption.long[1]
        if first.t == "Plain" or first.t == "Para" then
          for i = #prefix, 1, -1 do
            table.insert(first.content, 1, prefix[i])
          end
        end
      end
      return el
    end,
    Link = function(el)
      if el.attributes["reference-type"] == "ref" then
        local target = el.attributes["reference"]
        if target and ref_map[target] then
          el.content = { pandoc.Str(ref_map[target]) }
          return el
        end
      end
      return el
    end,
  })
end
