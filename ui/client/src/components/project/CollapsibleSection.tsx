import { ChevronRight, ExpandMore } from "@mui/icons-material";
import { Box, Collapse, IconButton, Stack, Typography } from "@mui/material";
import { ReactNode, useState } from "react";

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
      <Stack direction="row" alignItems="center" spacing={0.5} sx={{ mt: 2, mb: 1 }}>
        <IconButton size="small" aria-label={toggleLabel} aria-expanded={open} onClick={toggle}>
          {open && <ExpandMore fontSize="small" />}
          {!open && <ChevronRight fontSize="small" />}
        </IconButton>
        <Typography
          variant="overline"
          onClick={toggle}
          sx={{ color: 'text.secondary', fontWeight: 600, letterSpacing: 1, cursor: 'pointer', userSelect: 'none' }}
        >
          {title}
        </Typography>
        {actions}
      </Stack>
      <Collapse in={open} unmountOnExit>
        {children}
      </Collapse>
    </Box>
  );
};
