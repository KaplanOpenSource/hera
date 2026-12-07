import { ChevronRight, ExpandMore } from "@mui/icons-material";
import { Box, Collapse, IconButton } from "@mui/material";
import { ReactNode, useState } from "react";
import { SectionTitleBox } from "./SectionTitleBox";

// A titled section of the project panel that folds; it starts folded.
export const CollapsibleSection = ({
  title,
  actions,
  children,
}: {
  title: string,
  actions?: ReactNode,
  children: ReactNode,
}) => {
  const [open, setOpen] = useState(false);

  const toggle = () => {
    setOpen(!open);
  };

  let toggleLabel = `Expand ${title}`;
  if (open) {
    toggleLabel = `Collapse ${title}`;
  }

  return (
    <Box>
      <Box sx={{ mt: 1, mb: 0.5 }}>
        <SectionTitleBox
          title={title}
          onTitleClick={toggle}
          start={
            <IconButton size="small" sx={{ p: 0.25 }} aria-label={toggleLabel} aria-expanded={open} onClick={toggle}>
              {open && <ExpandMore fontSize="small" />}
              {!open && <ChevronRight fontSize="small" />}
            </IconButton>
          }
        >
          {actions}
        </SectionTitleBox>
      </Box>
      <Collapse in={open} unmountOnExit>
        {children}
      </Collapse>
    </Box>
  );
};
