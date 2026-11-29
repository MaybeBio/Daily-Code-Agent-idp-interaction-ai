-- Executive brief: builds the title block from metadata for two styles
-- (fair | iclr; default fair) and moves the "Bottom line" into it as the abstract.
local function esc(s)
  return (s:gsub("([\\#%%&_{}$~^])", function(c)
    if c == "\\" then return "\\textbackslash{}" end
    if c == "~" then return "\\textasciitilde{}" end
    if c == "^" then return "\\textasciicircum{}" end
    return "\\" .. c end))
end
local function str(m) return m and esc(pandoc.utils.stringify(m)) or "" end
local function raw(t) return pandoc.RawBlock("latex", t) end

function Pandoc(doc)
  local m = doc.meta
  local style = m.style and pandoc.utils.stringify(m.style) or "fair"
  local project, sub, date = str(m.project), str(m.subtitle), str(m.date)
  local byline = str(m.byline)
  local metaline = date .. (sub ~= "" and (" \\textperiodcentered{} " .. sub) or "")

  -- pull out "Bottom line" heading + callout div
  local blocks, abstract = {}, nil
  local i = 1
  while i <= #doc.blocks do
    local b = doc.blocks[i]
    local nxt = doc.blocks[i+1]
    if b.t == "Header" and pandoc.utils.stringify(b) == "Bottom line"
       and nxt and nxt.t == "Div" and nxt.classes:includes("bottomline") then
      abstract = nxt.content; i = i + 2
    else blocks[#blocks+1] = b; i = i + 1 end
  end

  local out = {}
  out[#out+1] = raw("\\renewcommand{\\bkfooter}{" .. (byline ~= "" and (byline .. " brief") or "Executive brief") .. "}")
  if style == "iclr" then
    out[#out+1] = raw("\\thispagestyle{bkfirst}\\vspace*{-0.5em}\n{\\noindent\\rule{\\linewidth}{4.5pt}}\\par\\vspace{1.1em}\n" ..
      "\\begin{center}{\\fontsize{19}{23}\\selectfont\\bfseries " .. project .. " --- Executive brief}\\end{center}\\vspace{0.4em}\n" ..
      "{\\noindent\\rule{\\linewidth}{0.6pt}}\\par\\vspace{0.9em}\n" ..
      "\\begin{center}" .. (byline ~= "" and ("{\\bfseries " .. byline .. "}\\\\[0.2em]") or "") .. "{\\small " .. metaline .. "}\\end{center}\\vspace{0.6em}")
    if abstract then
      out[#out+1] = raw("\\begin{center}{\\large\\bfseries Bottom line}\\end{center}\\vspace{-0.3em}\n\\begin{quote}\\small")
      for _, b in ipairs(abstract) do out[#out+1] = b end
      out[#out+1] = raw("\\end{quote}\\vspace{0.4em}")
    end
  else
    out[#out+1] = raw("\\thispagestyle{bkfirst}")
    out[#out+1] = raw("\\begin{bkcard}\n{\\bksans\\fontsize{21}{25}\\selectfont\\bfseries " .. project ..
      "\\\\[-0.1em] Executive brief}\\par\\vspace{0.6em}\n" ..
      "{\\bksans\\small\\bfseries " .. (byline ~= "" and (byline .. " \\textperiodcentered{} ") or "") .. metaline .. "}\\par\\vspace{0.8em}")
    if abstract then
      out[#out+1] = raw("{\\small")
      for _, b in ipairs(abstract) do out[#out+1] = b end
      out[#out+1] = raw("}")
    end
    out[#out+1] = raw("\\end{bkcard}\\vspace{0.6em}")
  end
  for _, b in ipairs(blocks) do out[#out+1] = b end
  doc.blocks = out
  return doc
end
