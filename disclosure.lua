-- Puts the AI disclosure at the top of every page, so no page can be rendered without it.
local text = "**AI disclosure.** This page was written by Claude, an AI model made by Anthropic, under Alex Coppock's direction: the declaration, the simulation code, the figures, and the prose. The declared estimators are checked against the published estimates on the real data. Alex has not checked every other number by hand."
local style = "border-left: 3px solid #999; padding: 0.5em 1em; margin-bottom: 1.5em; font-size: 0.9em; color: #555;"

function Pandoc(doc)
  local blocks = pandoc.read(text, "markdown").blocks
  local attr = pandoc.Attr("ai-disclosure", {}, {style = style})
  table.insert(doc.blocks, 1, pandoc.Div(blocks, attr))
  return doc
end
